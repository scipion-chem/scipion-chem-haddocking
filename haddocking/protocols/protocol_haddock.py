# **************************************************************************
# *
# * Authors:     Daniel Del Hoyo (ddelhoyo@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import json, os, re
from Bio.PDB import PDBParser, MMCIFParser

from pyworkflow.protocol import params
from pwem.protocols import EMProtocol
from pwem.objects import SetOfAtomStructs, AtomStruct

from pwchem.utils import clusterSurfaceCoords, createPocketFile, getBaseName, pdbFromASFile, getBaseFileName, \
  natural_sort, gunzipFile

from ..constants import HADDOCK_DIC, DEF_PROTOCOL, HADDOCK_HEADER, NANOBODY_PROTOCOL, NANOBODY_URL, \
  CAPRIEVAL_DIR, CAPRI_MODULE
from .. import Plugin as haddockPlugin

FROM_ACTIVE = 'From active'
RIGDOC, FLEXREF, EMMIN, CLUST, SELMOD, SELCLUST, CAPRI, CONTACT = list(range(8))
DEFAULT_WF, MANUAL_WF, NANOBODY_WF = list(range(3))


class ProtHaddockPrediction(EMProtocol):
  """Run protein-protein interaction predictions using HADDOCK3 software from Bonvin Lab"""
  _label = 'HADDOCK protein interaction prediction'
  _haddockSteps = ['Rigid docking', 'Flexible refinement', 'Energy minimization', 'Clustering FCC',
   'Select top models', 'Select top clusters', 'CAPRI evaluation', 'Contact analysis']

  def _defineParams(self, form):
    form.addSection(label='Input')
    for i in range(1, 3):
      form = self._defineInputParams(form, i)

    # todo: optional: create unambiguous restraints
    # form.addSection(label='Specific restraints')
    # self._defineSpecificRestraints(form)

    form.addSection(label='Ambiguous restraints')
    form.addParam(f'filterSurface', params.FloatParam, default=0.15,
                  label=f'Minimum surface accessibility: ',
                  help=f'Filter the defined restraint residues for a minimum surface accessibility')

    for i in range(1, 3):
      form = self._defineAmbRestraints(form, i)

    form.addSection(label='Execution workflow')
    form.addParam(f'workflowType', params.EnumParam, label='Define workflow: ',
                    choices=['Default', 'Manually', 'Nanobody-antigen'], default=DEFAULT_WF,
                    display=params.EnumParam.DISPLAY_HLIST,
                    help="Which workflow to run.\n\n"
                         "Default: rigidDock+selection+flexDock+energyMin+analysis.\n\n"
                         "Manually: define the steps one by one below.\n\n"
                         "Nanobody-antigen: the workflow of the HADDOCK3 nanobody-antigen tutorial "
                         "(topoaa, rigidbody, caprieval, seletop, flexref, caprieval, emref, caprieval, clustfcc, "
                         "seletopclusts, caprieval, contactmap), with the parameter values recommended there. "
                         f"See {NANOBODY_URL}")

    form.addParam(f'stepType', params.EnumParam, label='Define step: ',
                  choices=self._haddockSteps, default=0, condition=f'workflowType=={MANUAL_WF}',
                  help="Which workflow step to add. In any case, the topologies are calculated as first step.")

    iGroup = form.addGroup(f'Rigid docking', condition=self.getManualCondition([RIGDOC]))
    iGroup.addParam('sampling', params.IntParam, default=20, label='Number of generated models: ',
                    condition=self.getManualCondition([RIGDOC]),
                    help='Number of generated models with rigid body fitting.' 
                         'Rigid body energy minimization with CNS')

    sGroup = form.addGroup(f'Model selection', condition=self.getManualCondition([SELMOD]))
    sGroup.addParam('selectModel', params.IntParam, default=10, label='Number of selected models: ',
                    help='Number of selected models with best scores from the previous step')

    sGroup = form.addGroup(f'Flexible refinement/Energy minimization',
                           condition=self.getManualCondition([FLEXREF, EMMIN]))
    sGroup.addParam('tolerance', params.IntParam, default=5, label='Failure tolerance percentage: ',
                    condition=self.getManualCondition([FLEXREF, EMMIN]),
                    help='Percentage of allowed failures for a module to successfully complete')

    scGroup = form.addGroup(f'Cluster selection', condition=self.getManualCondition([SELCLUST]))
    scGroup.addParam('selectCluster', params.IntParam, default=5, label='Number of selected clusters: ',
                     help='Number of selected clusters with best scores from the previous step')

    form.addParam(f'addStep', params.LabelParam, label='Add defined step: ',
                  help="Add defined step to the workflow")

    sumGroup = form.addGroup(f'Workflow', condition=f'workflowType=={MANUAL_WF}')
    sumGroup.addParam('workflowSum', params.TextParam, default='', label='Workflow steps: ',
                      condition=f'workflowType=={MANUAL_WF}', width=70, height=10,
                      help='Workflow steps manually defined. In any case, the topologies are calculated as first step.'
                           '\nIf you want to add any HADDOCK parameter, you can do so following the format in '
                           'comma-separated:\n\nsteName:: paramName1: paramValue1, paramName2: paramValue2')

    self._defineNanobodyParams(form)
    self._defineReferenceParams(form)

    form.addParallelSection(threads=4, mpi=1)

  def _defineReferenceParams(self, form):
    rGroup = form.addGroup('CAPRI reference')
    rGroup.addParam('useReference', params.BooleanParam, default=False, label='Use a reference structure: ',
                    help="Whether to evaluate the models against a known structure of the complex. The CAPRI "
                         "evaluation steps then report how close each model is to that reference (i-RMSD, Fnat, "
                         "l-RMSD, il-RMSD, DockQ).\n\nIf no reference is given, HADDOCK uses the best scoring model "
                         "as reference instead, so those columns only measure how similar each model is to the top "
                         "one, not how accurate it is.\n\nA reference is only available when the answer is already "
                         "known, so this is meant to benchmark a docking setup on a solved complex, or to compare "
                         "the models against a homologous complex. HADDOCK aligns the sequences of the reference "
                         "and the models, so they do not need to be identical.")
    rGroup.addParam('refStruct', params.PointerParam, pointerClass='AtomStruct', allowsNull=True,
                    condition='useReference', label='Reference structure: ',
                    help="Structure of the complex to evaluate the models against. It must contain the two "
                         "partners, one chain each.")

    for num in range(1, 3):
      rGroup.addParam(f'refChain_{num}', params.StringParam, default='', condition='useReference',
                      label=f'Reference chain of input {num}: ',
                      help=f"Chain of the reference structure corresponding to input {num}. Mind that HADDOCK "
                           f"names the chains by input order, so the chain you choose here is renamed to "
                           f"'{self.getSegId(num)}' and renumbered from 1, as input {num} itself is. Choosing the "
                           f"chains the wrong way round gives meaningless metrics instead of an error.\n\nUse the "
                           f"magnifying glass to list the chains of the reference structure.")
    return form

  def _defineNanobodyParams(self, form):
    nGroup = form.addGroup('Nanobody-antigen workflow', condition=f'workflowType=={NANOBODY_WF}')
    nGroup.addParam('nanobodyTutorial', params.LabelParam, label=NANOBODY_URL,
                    help="HADDOCK3 nanobody-antigen tutorial this workflow reproduces. The nanobody input is meant to "
                         "be an ensemble of predicted models (e.g. AlphaFold2 and ImmuneBuilder), the active "
                         "restraints of the nanobody the exposed CDR residues, and the active restraints of the "
                         "antigen the epitope residues.")
    nGroup.addParam('nbSampling', params.IntParam, default=1000, label='Number of generated models: ',
                    help='Number of models generated by the rigid body docking (rigidbody sampling). The tutorial '
                         'uses 1000, and 200 in its reduced-sampling variant for less powerful machines.')
    nGroup.addParam('nbSelect', params.IntParam, default=200, label='Number of selected models: ',
                    help='Number of best scoring rigid body models passed to the flexible refinement (seletop '
                         'select). The tutorial uses 200, and 50 in its reduced-sampling variant.')
    nGroup.addParam('nbTolerance', params.IntParam, default=10, label='Failure tolerance percentage: ',
                    help='Percentage of allowed failures for the flexible refinement to successfully complete '
                         '(flexref tolerance). The tutorial uses 10.')
    nGroup.addParam('nbTopModels', params.IntParam, default=4, label='Number of models per cluster: ',
                    help='Number of best scoring models kept from each cluster (seletopclusts top_models). '
                         'The tutorial uses 4.')
    return form

  def getManualCondition(self, stepNums):
    return f'workflowType=={DEFAULT_WF} or (workflowType=={MANUAL_WF} and stepType in {stepNums})'

  def _defineInputParams(self, form, num=1):
    iGroup = form.addGroup(f'Input_{num}')
    iGroup.addParam(f'inputAtomStruct_{num}', params.PointerParam, pointerClass="AtomStruct",
                    label=f'Input atom struct {num}: ',
                    help="Input AtomStruct to predict the interaction on")
    return form

  def _defineSpecificRestraints(self, form):
    rGroup = form.addGroup(f'Specific distance restraints')
    for num in range(1, 3):
      rGroup = self._defineSelectionParams(rGroup, num, atomCond='True', specName='_spec')

  def _defineSelectionParams(self, group, num, cond='True', atomCond='False', specName=''):
    group.addParam(f'chain_name{specName}_{num}', params.StringParam, label=f'Chain of interest {num}', condition=cond,
                   help='Specify the chain of the structure of interest')
    group.addParam(f'restrRes{specName}_{num}', params.StringParam, label=f'Residue(s) of interest {num}: ',
                   condition=cond,
                   help=f"Select a list of residues of ambiguous restraints in {num} or a single residue to "
                        f"define specific atom restraints")

    group.addParam(f'restrAtom{specName}_{num}', params.StringParam, label=f'Atom of interest {num}: ',
                   condition=f'{cond} and {atomCond}',
                   help=f"Select an atom to define specific restraints for input {num}")
    return group


  def _defineAmbRestraints(self, form, num=1):
    rGroup = form.addGroup(f'Ambiguous restraints_{num}')
    rGroup.addParam(f'restrType_{num}', params.EnumParam, label=f'Restraints type {num}: ',
                    choices=['Active', 'Passive'], default=0, display=params.EnumParam.DISPLAY_HLIST,
                    help=f"Type of restraints to define for input {num}")
    rGroup.addParam(f'restrSource{num}', params.EnumParam, label=f'Define restraints {num} from: ',
                    choices=['Structural ROI', 'Manual'], default=0, display=params.EnumParam.DISPLAY_HLIST,
                    help=f"Source of restraints for input {num}")
    rGroup.addParam(f'restrROIs_{num}', params.PointerParam, label=f'ROIs set for active restraints {num}: ',
                    condition=f'restrSource{num}==0', pointerClass='SetOfStructROIs', allowsNull=True,
                    help=f"Input ROIs active restraints for input {num}")
    rGroup.addParam(f'restrROI_{num}', params.StringParam, label=f'Chosen ROI for active restraints {num}: ',
                    condition=f'restrSource{num}==0',
                    help=f"Input ROIs active restraints for input {num}")

    rGroup = self._defineSelectionParams(rGroup, num, cond=f'restrSource{num}==1')

    rGroup.addParam(f'addRestraint_{num}', params.LabelParam, label=f'Add defined restraints {num}',
                    help=f'Add defined active restraints for input {num}')
    rGroup.addParam(f'activeRestr_{num}', params.TextParam, width=70, height=2, default='',
                    label=f'Active restraints summary {num}: ',
                    help=f'Summary of the active restraints defined for input {num}')
    rGroup.addParam(f'passiveRestr_{num}', params.TextParam, width=70, height=3, default=f'{FROM_ACTIVE}\n',
                    label=f'Passive restraints summary {num}: ',
                    help=f'Summary of the passive restraints defined for input {num}.'
                         f'{FROM_ACTIVE} will automatically define those residues close to the active ones defined.'
                         f'You can be delete and define residues manually or add further passive residues')
    return form

  def getInputROI(self, num=1):
    roiStr = getattr(self, f'restrROI_{num}').get()
    for roi in getattr(self, f'restrROIs_{num}').get():
      if roi.__str__() == roiStr:
        return roi

  def createElementLine(self, num=1):
    if getattr(self, f'restrSource{num}').get() == 0:
      inROI = self.getInputROI(num)
      rList = inROI.getDecodedCResidues()

    else:
      inChain, inRes = getattr(self, f'chain_name_{num}').get(), getattr(self, f'restrRes_{num}').get()
      chName = json.loads(inChain)['chain']
      resIdxs = list(map(int, json.loads(inRes)['index'].split('-')))
      rList = [f'{chName}_{i}' for i in range(resIdxs[0], resIdxs[1] + 1)]
    return rList

  def createStepLine(self):
      stepNum = self.stepType.get()
      stepName = self._haddockSteps[stepNum]

      s = f'{stepName}:: '
      if stepNum == RIGDOC:
          s += f'sampling: {self.sampling.get()}'
      elif stepNum in [FLEXREF, EMMIN]:
          s += f'tolerance: {self.tolerance.get()}'
      elif stepNum in [SELMOD]:
        s += f'select: {self.selectModel.get()}'
      elif stepNum in [SELCLUST]:
        s += f'top_models: {self.selectCluster.get()}'
      return s


  def _insertAllSteps(self):
    self._insertFunctionStep(self.convertStep)
    self._insertFunctionStep(self.defineRestrictionsStep)
    self._insertFunctionStep(self.predictStep)
    self._insertFunctionStep(self.defineOutputStep)
  
  ############### STEP FUNCTIONS #################### 
  
  def convertStep(self):
    for num in range(1, 3):
      pdbFromASFile(self.getInputFile(num), self.getPDBFile(num), self.getInputStruct(num))
  
  def defineRestrictionsStep(self):
    for num in range(1, 3):
      self.createMergedPDB(num)
    self.prepareReference()

    # Create restraint files to keep the chains of each input together
    self.restraintChains()
    self.createRestraintsFile()
  
  def predictStep(self):
    confFile = self.buildConfFile()
    haddockPlugin.runHaddock(self, 'haddock3', confFile, cwd=self._getExtraPath())

  def defineOutputStep(self):

    modelFiles = self.getOutputModelFiles()
    outSet = SetOfAtomStructs.create(self._getPath())
    for mFile in modelFiles:
        scoresDic = self.parseOutputFile(mFile)

        outAS = AtomStruct(filename=mFile)
        for scoreName, score in scoresDic.items():
            setattr(outAS, scoreName, params.Float(score))

        outSet.append(outAS.clone())

    self._defineOutputs(**{'outputStructures': outSet})


  ############### MAIN FUNCTIONS #################### 
  
  def createMergedPDB(self, num):
    # Creating merged chains file needed for HADDOCK
    segId = self.getSegId(num)
    inFile, mergedFile = self.getPDBFile(num), self.getMergedFile(num)

    mergeArgs = f'pdb_chain -{segId} {inFile} | pdb_reres -1 > {mergedFile}'
    haddockPlugin.runScript(self, '', mergeArgs, HADDOCK_DIC, scriptDir='', pyStr='')
    return mergedFile

  def prepareReference(self):
    '''Builds the CAPRI reference with the chain names and the residue numbering of the HADDOCK models:
    the chain chosen for each input is renamed to its segId and renumbered from 1
    '''
    if not self.useReference.get():
      return

    refPDB = self.getReferencePDBFile()
    pdbFromASFile(self.getReferenceInputFile(), refPDB, self.getReferenceStruct())

    partFiles = []
    for num in range(1, 3):
      chain, partFile = self.getReferenceChain(num), self.getReferencePartFile(num)
      selArgs = f'pdb_selchain -{chain} {refPDB} | pdb_chain -{self.getSegId(num)} | pdb_reres -1 > {partFile}'
      haddockPlugin.runScript(self, '', selArgs, HADDOCK_DIC, scriptDir='', pyStr='')
      if not self.getAtomLines(partFile):
        raise ValueError(f'No atoms were extracted from chain {chain} of the reference structure for input {num}. '
                         f'The chains of the reference are {", ".join(self.getReferenceChains())}')
      partFiles.append(partFile)

    with open(self.getReferenceFile(), 'w') as f:
      for partFile in partFiles:
        f.write(''.join(self.getAtomLines(partFile)) + 'TER\n')
      f.write('END\n')

  def restraintChains(self):
    oStr = ''
    for num in range(1,3):
      mFile = self.getMergedFile(num)
      oStr += haddockPlugin.runHaddock(self, 'haddock3-restraints restrain_bodies ', mFile,
                                      cwd=self._getExtraPath(), popen=True).strip() + '\n'

    if oStr:
      with open(self.getChainRestrainstsFile(), 'w') as f:
        f.write(oStr)
  
  def createRestraintsFile(self):
    mapRes, segIds = {}, ['A', 'B']
    for i in range(2):
      mapRes[segIds[i]] = self.getMappedResidues(i+1)

    rFile = self.getAmbRestrFile()
    with open(rFile, 'w') as f:
      for i in range(2):
        segId1, segId2 = segIds[i], segIds[i-1]
        f.write(f'! HADDOCK AIR restraints for partner {segId1}\n!\n')
        actStrs = [f'\t ( resid {actNum} and segid {segId2})' for actNum in mapRes[segId2]['active']]
        pasStrs = [f'\t ( resid {pasNum} and segid {segId2})' for pasNum in mapRes[segId2]['passive']]
        if not actStrs + pasStrs:
          continue

        for actNum in mapRes[segId1]['active']:
          f.write(f'assign ( resid {actNum} and segid {segId1})\n\t(\n')
          f.write(f'\n\tor\n'.join(actStrs + pasStrs))
          f.write(f'\n\t)  2.0 2.0 0.0\n!\n')
  
  def getMappedResidues(self, num):
    '''Returns a dictionary {'active': [], 'passive': []} with the mapped numbers of the defined residues
    '''
    restrDic = self.parseDefinedRes(num)
    restrDic = self.filterSASA(restrDic, num)
    return restrDic

  def buildConfFile(self):
    confFile = self.getConfFile()
    cwd = self.getRunDir()
    nCores = self.numberOfThreads.get() - 1 if self.numberOfThreads.get() > 1 else 1
    inFile1, inFile2 = self.getMergedFile(1), self.getMergedFile(2)
    ambRestrFile, unambRestrFile = self.getAmbRestrFile(), self.getChainRestrainstsFile()

    confStr = HADDOCK_HEADER.format(cwd, nCores, inFile1, inFile2)
    confStr += self.getWorkflowStr(ambRestrFile, unambRestrFile)

    with open(confFile, 'w') as f:
        f.write(confStr)
    return confFile

  def getWorkflowStr(self, ambRestrFile, unambRestrFile):
      wfType = self.workflowType.get()
      if wfType == MANUAL_WF:
          wfStr = self.buildConfStr(self.parseManualWorkflow(), ambRestrFile, unambRestrFile)
      elif wfType == NANOBODY_WF:
          wfStr = self.buildNanobodyConfStr(ambRestrFile, unambRestrFile)
      else:
          wfStr = self.buildDefaultConfStr(ambRestrFile, unambRestrFile)
      return self.addReferenceToConf(wfStr)

  def addReferenceToConf(self, confStr):
      refFile = self.getReferenceFile()
      if not refFile:
          return confStr
      return confStr.replace(CAPRI_MODULE, f'{CAPRI_MODULE}\nreference_fname = "{refFile}"')

  def buildDefaultConfStr(self, ambRestrFile, unambRestrFile):
      tol = self.tolerance.get()
      sampling, select = self.sampling.get(), self.selectModel.get()
      nPerCluster = self.selectCluster.get()
      return DEF_PROTOCOL.format(ambRestrFile, unambRestrFile, sampling, select, tol, ambRestrFile,
                                 unambRestrFile, tol, ambRestrFile, unambRestrFile, nPerCluster)

  def buildNanobodyConfStr(self, ambRestrFile, unambRestrFile):
      restrStr = f'ambig_fname = "{ambRestrFile}"\n'
      if self.hasChainRestraints(unambRestrFile):
          restrStr += f'unambig_fname = "{unambRestrFile}"\n'

      return NANOBODY_PROTOCOL.format(restraints=restrStr, sampling=self.nbSampling.get(),
                                      select=self.nbSelect.get(), tolerance=self.nbTolerance.get(),
                                      topModels=self.nbTopModels.get())

  def hasChainRestraints(self, unambRestrFile):
      if not os.path.exists(unambRestrFile):
          return False
      with open(unambRestrFile) as f:
          return 'assign' in f.read().lower()

  def parseManualWorkflow(self):
      stepsList = []
      for line in self.workflowSum.get().split('\n'):
        line = line.split(')')[-1]
        if line.strip():
          stepName, argsStr = line.split('::')

          curStep = {}
          for argsPair in argsStr.split(','):
            if ':' in argsPair:
                argName, argValue = argsPair.split(':')
                curStep[argName] = argValue

          stepsList.append((stepName, curStep))

      return stepsList

  def buildConfStr(self, stepsList, ambRestrFile, unambRestrFile):
      s = '[topoaa]\n\n'
      h = self._haddockSteps
      for stepName, stepDic in stepsList:
          stepName = stepName.strip()
          if stepName == h[RIGDOC]:
              s += f'[rigidbody]\nambig_fname = "{ambRestrFile}"\nunambig_fname = "{unambRestrFile}"\n'
          elif stepName == h[FLEXREF]:
              s += f'[flexref]\nambig_fname = "{ambRestrFile}"\nunambig_fname = "{unambRestrFile}"\n'
          elif stepName == h[EMMIN]:
              s += f'[emref]\nambig_fname = "{ambRestrFile}"\nunambig_fname = "{unambRestrFile}"\n'
          elif stepName == h[CLUST]:
              s += f'[clustfcc]\n'
          elif stepName == h[SELMOD]:
              s += f'[seletop]\n'
          elif stepName == h[SELCLUST]:
              s += f'[seletopclusts]\n'
          elif stepName == h[CAPRI]:
              s += f'[caprieval]\n'
          elif stepName == h[CONTACT]:
              s += f'[contactmap]\n'

          for argName, argValue in stepDic.items():
              s += f'{argName} = {argValue}\n'

          s += '\n'
      return s

  ############### PARSER FUNCTIONS ####################
  
  def parseDefinedRes(self, num):
    '''Returns a dictionary {'active': [], 'passive': []} with the defined active and passive residues.
    Residues present in both lists are deleted from passive
    '''
    mapDic = self.buildMapDic(num)
    pasStr = getattr(self, f'passiveRestr_{num}').get() or ''

    act = self.mapDefinedResidues(num, 'active', mapDic)
    pas = self.mapDefinedResidues(num, 'passive', mapDic)

    if act and FROM_ACTIVE in pasStr:
        segId = self.getSegId(num)
        mergedFile = self.getMergedFile(num)
        args = f'{mergedFile} -c {segId} {",".join(act)}'
        nPas = haddockPlugin.runHaddock(self, 'haddock3-restraints passive_from_active ', args,
                                        cwd=self._getExtraPath(), popen=True).split()
        pas = list(set(pas).union(set(nPas))) if pas else nPas

    pas = list(set(pas).difference(set(act)))
    return {'active': act, 'passive': pas}

  def getDefinedResidues(self, num, kind):
    '''Returns the residue ids (chain_resnum) defined as active/passive for an input, ignoring the
    FROM_ACTIVE keyword and the empty entries of the summary text
    '''
    resStr = getattr(self, f'{kind}Restr_{num}').get() or ''
    resIds = [resId.strip() for resId in resStr.replace('\n', ',').split(',')]
    return [resId for resId in resIds if resId and resId != FROM_ACTIVE]

  def mapDefinedResidues(self, num, kind, mapDic):
    resIds = self.getDefinedResidues(num, kind)
    unknown = [resId for resId in resIds if resId not in mapDic]
    if unknown:
      raise ValueError(f'The {kind} restraint residues {", ".join(unknown)} defined for input {num} are not '
                       f'present in its structure')
    return [mapDic[resId] for resId in resIds]

  def getRestraintResidues(self):
    '''Returns {segId: {'active': [...], 'passive': [...]}} with the residue numbers written in the ambiguous
    restraints file, already in the numbering of the output models
    '''
    resDic = {self.getSegId(num): {'active': set(), 'passive': set()} for num in range(1, 3)}
    restrFile = self.getAmbRestrFile()
    if not os.path.exists(restrFile):
      return {segId: {kind: [] for kind in kinds} for segId, kinds in resDic.items()}

    with open(restrFile) as f:
      blocks = f.read().split('assign')[1:]

    for block in blocks:
      head = re.match(r'\s*\(\s*resid (\d+) and segid (\w)\)', block)
      if not head:
        continue
      resDic[head.group(2)]['active'].add(int(head.group(1)))
      for resNum, segId in re.findall(r'\( resid (\d+) and segid (\w)\)', block[head.end():]):
        resDic[segId]['passive'].add(int(resNum))

    return {segId: {'active': sorted(kinds['active']),
                    'passive': sorted(kinds['passive'] - kinds['active'])} for segId, kinds in resDic.items()}

  def parseSASAFile(self, sasaFile):
    '''Return a dictionary {chain_resnum: [backboneSASA, sideSASA]}'''
    sasaDic = {}
    with open(sasaFile) as f:
      for line in f:
        sline = line.split()
        sasaDic[sline[0]] = [sline[2], sline[3]]
    return sasaDic

  def parseOutputFile(self, mFile):
    sDic = {}
    with open(mFile) as f:
        for line in f:
            if line.startswith('REMARK HADDOCK score:'):
                sDic['HaddockScore'] = float(line.split()[-1])
            elif line.startswith('REMARK Binding energy:'):
                sDic['BindingEnergy'] = float(line.split()[-1])
            elif line.startswith('REMARK buried surface area:'):
                sDic['BuriedSurfaceArea'] = float(line.split()[-1])
    return sDic


  ############### UTIL FUNCTIONS ####################

  def getSegId(self, num):
    return 'A' if num == 1 else 'B'

  def calculateFreeSASA(self, num):
    inFile = self.getMergedFile(num)
    oFile = self._getExtraPath(f'input_{num}_SASA.txt')
    args = f'{os.path.abspath(inFile)} {os.path.abspath(oFile)}'
    haddockPlugin.runScript(self, 'calculateFreeSASA.py', args, HADDOCK_DIC, cwd=self._getExtraPath())
    return oFile

  def filterSASA(self, defRes, num):
    segId = self.getSegId(num)
    sasaDic = self.parseSASAFile(self.calculateFreeSASA(num))
    minSASA = self.filterSurface.get()

    nDefRes = {}
    for k in defRes:
      nDefRes[k] = []
      for res in defRes[k]:
        if res.strip():
          resId = f'{segId}_{res}'
          if float(sasaDic[resId][0]) >= minSASA or \
                  (sasaDic[resId][1] != 'nan' and float(sasaDic[resId][1]) >= minSASA):
            nDefRes[k].append(res)

    for k in nDefRes:
      nDefRes[k].sort()
    return nDefRes

  def buildMapDic(self, num):
    '''Returns a dictionary with the mapped residues from the original to the merged form
    {"ori_Id": "mergeId"}
    '''
    resNumDic = {}
    inASFile = self.getInputFile(num)
    parser = PDBParser if inASFile.endswith('.pdb') else MMCIFParser
    structModel = parser().get_structure(getBaseName(inASFile), inASFile)[0]

    c = 1
    for chain in structModel.get_chains():
      for res in chain.get_residues():
        resNumDic[f'{chain.get_id()}_{res.get_id()[1]}'] = str(c)
        c += 1
    return resNumDic


  ############### FILES FUNCTIONS ####################
  
  def getInputStruct(self, num):
    return getattr(self, f'inputAtomStruct_{num}').get()

  def getInputFile(self, num):
    return os.path.abspath(self.getInputStruct(num).getFileName())

  def getPDBFile(self, num):
    pdbFile = getBaseFileName(self.getInputFile(num)).replace('.cif', '.pdb')
    return os.path.abspath(self._getExtraPath(pdbFile))

  def getMergedFile(self, num):
    return os.path.abspath(self._getExtraPath(f'inputFile_{num}.pdb'))

  def getChainRestrainstsFile(self):
    return os.path.abspath(self._getExtraPath(f'chainRestraints.tbl'))

  def getAmbRestrFile(self):
    return os.path.abspath(self._getExtraPath(f'restraints.tbl'))

  def getRunDir(self):
      return os.path.abspath(self._getExtraPath('execution'))

  def getConfFile(self):
    return os.path.abspath(self._getExtraPath('confFile.txt'))

  def getAtomLines(self, pdbFile):
    with open(pdbFile) as f:
      return [line for line in f if line.startswith(('ATOM', 'HETATM'))]

  def getReferenceStruct(self):
    return self.refStruct.get()

  def getReferenceInputFile(self):
    return os.path.abspath(self.getReferenceStruct().getFileName())

  def getReferenceChain(self, num):
    chainStr = (getattr(self, f'refChain_{num}').get() or '').strip()
    if chainStr.startswith('{'):
      chainStr = json.loads(chainStr)['chain'].strip()
    return chainStr

  def getReferenceChains(self):
    '''Returns the chain ids present in the reference structure'''
    inFile = self.getReferenceInputFile()
    parser = PDBParser if inFile.endswith('.pdb') else MMCIFParser
    structModel = parser(QUIET=True).get_structure(getBaseName(inFile), inFile)[0]
    return [chain.get_id() for chain in structModel.get_chains()]

  def getReferencePDBFile(self):
    return os.path.abspath(self._getExtraPath('reference_input.pdb'))

  def getReferencePartFile(self, num):
    return os.path.abspath(self._getExtraPath(f'reference_{num}.pdb'))

  def getReferenceFile(self):
    return os.path.abspath(self._getExtraPath('reference.pdb')) if self.useReference.get() else ''

  def getCaprievalSteps(self):
    '''Returns the names of the caprieval directories written in the run directory, in execution order'''
    runDir = self.getRunDir()
    if not os.path.isdir(runDir):
      return []

    capriDirs = [oDir for oDir in os.listdir(runDir) if oDir.endswith(CAPRIEVAL_DIR)
                 and os.path.isdir(os.path.join(runDir, oDir))]
    return natural_sort(capriDirs)

  def getCaprievalDir(self, stepName):
    return os.path.join(self.getRunDir(), stepName)

  def getCapriReference(self, capriDir):
    '''Returns the reference structure used by a caprieval step, empty if the best scoring model was used'''
    paramsFile = os.path.join(capriDir, 'params.cfg')
    if not os.path.exists(paramsFile):
      return ''

    with open(paramsFile) as f:
      for line in f:
        if line.strip().startswith('reference_fname'):
          return line.split('=', 1)[1].strip().strip('"')
    return ''

  def getOutputModelFiles(self):
    runDir = self.getRunDir()
    oDirs = [os.path.join(runDir, oDir) for oDir in os.listdir(runDir) if len(oDir.split('_')) == 2]
    oDirs = [oDir for oDir in oDirs if os.path.isdir(oDir)]
    oDirs = natural_sort(oDirs, rev=True)

    mFiles, i = [], 0
    while i < len(oDirs):
        oDir = oDirs[i]
        for file in os.listdir(oDir):
            if file.endswith('.pdb.gz'):
                oFile = self._getPath(file.replace('.pdb.gz', '.pdb'))
                gunzipFile(os.path.join(oDir, file), oFile)
                mFiles.append(oFile)
                i = len(oDirs)
        i += 1
    return mFiles

  ############### MANAGER FUNCTIONS ####################,

  def _validate(self):
    errors = self.validateRestraints() + self.validateReference()
    if self.workflowType.get() == NANOBODY_WF and self.nbSelect.get() > self.nbSampling.get():
      errors.append(f'The number of selected models ({self.nbSelect.get()}) cannot be larger than the number of '
                    f'generated models ({self.nbSampling.get()}) in the Nanobody-antigen workflow.')
    return errors

  def validateReference(self):
    if not self.useReference.get():
      return []
    elif not self.getReferenceStruct():
      return ['No reference structure selected. Choose one or uncheck "Use a reference structure".']

    errors, refChains = [], self.getReferenceChains()
    chosen = [self.getReferenceChain(num) for num in range(1, 3)]
    for num, chain in enumerate(chosen, start=1):
      if not chain:
        errors.append(f'No reference chain defined for input {num}. The chains of the reference structure are '
                      f'{", ".join(refChains)}.')
      elif chain not in refChains:
        errors.append(f'The chain "{chain}" chosen for input {num} is not present in the reference structure, '
                      f'whose chains are {", ".join(refChains)}.')

    if not errors and chosen[0] == chosen[1]:
      errors.append(f'The same reference chain "{chosen[0]}" was chosen for both inputs. Each input must be '
                    f'matched to a different chain of the reference structure.')
    return errors

  def validateRestraints(self):
    errors = []
    actDefined = [bool(self.getDefinedResidues(num, 'active')) for num in range(1, 3)]
    if not any(actDefined):
      errors.append('No active restraint residues defined for any input. HADDOCK writes one ambiguous restraint '
                    'per active residue and uses the passive ones only as their possible partners, so defining '
                    'passive residues alone on both inputs writes an empty restraints file and the docking would '
                    'run unrestrained. Leaving the active residues of one input empty is fine, that is the loose '
                    'interface setup, but at least one of the two inputs needs active residues. Define them in the '
                    '"Ambiguous restraints" tab and press the "Add defined restraints" wizard so that they appear '
                    'in the "Active restraints summary".')

    for num in range(1, 3):
      if not actDefined[num - 1] and not self.getDefinedResidues(num, 'passive'):
        errors.append(f'Input {num} has neither active nor passive restraint residues. HADDOCK needs at least '
                      f'passive residues on the partner of an active one, so define the interface residues of '
                      f'input {num} as active, or as passive if you only know them approximately. Note that '
                      f'"{FROM_ACTIVE}" only derives passive residues when that same input has active ones.')
    return errors

