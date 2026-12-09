# **************************************************************************
# *
# * Authors:     Judith Maestro (judith.maestro@cnb.csic.es)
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

import os, re

from pyworkflow.protocol import params
from pyworkflow.utils import Message
from pwem.protocols import EMProtocol
from pwem.objects import AtomStruct

from pwchem.utils import pdbFromASFile

from haddocking import Plugin


class ProtMakeEnsemble(EMProtocol):
  """Builds a multi-model PDB ensemble from several structures using pdb_mkensemble
  (pdb-tools) followed by pdb_tidy. Each input structure becomes one MODEL of the
  output file, which can be used directly as a single input for HADDOCK. Optionally, the composition
  of the models is checked with pdb_chkensemble."""
  _label = 'Make ensemble (pdb-tools)'

  def _defineParams(self, form):
    form.addSection(label=Message.LABEL_INPUT)
    form.addParam('inputStructs', params.MultiPointerParam, pointerClass='AtomStruct',
                  label='Input structures: ',
                  help='Structures to be included as models of the ensemble, in the given order. '
                       'They should have the same chains/residues numbering.')
    form.addParam('checkEnsemble', params.BooleanParam, default=True, label='Check ensemble composition: ',
                  help='Run pdb_chkensemble on the ensemble to check that all the models have the same '
                       'composition (atoms, residues and chains). The full report is saved in the extra '
                       'folder and a summary is shown in the protocol summary. A difference does not stop '
                       'the protocol.\n\nThe check compares atom serial numbers, names, residues, chains and '
                       'residue numbers, so models with and without hydrogens are also reported as different, '
                       'even if they are the same molecule.')

  def _insertAllSteps(self):
    self._insertFunctionStep(self.makeEnsembleStep)
    if self.checkEnsemble.get():
      self._insertFunctionStep(self.checkEnsembleStep)
    self._insertFunctionStep(self.createOutputStep)

  def getEnsembleFile(self):
    return self._getPath('ensemble.pdb')

  def getCheckFile(self):
    return self._getExtraPath('chkensemble.txt')

  def getModelFile(self, num):
    return self._getExtraPath(f'model_{num}.pdb')

  def makeEnsembleStep(self):
    pdbFiles = []
    for i, ptr in enumerate(self.inputStructs):
      pdbFile = os.path.abspath(self.getModelFile(i + 1))
      pdbFromASFile(ptr.get().getFileName(), pdbFile, ptr.get())
      pdbFiles.append(pdbFile)

    outFile = os.path.abspath(self.getEnsembleFile())
    args = f'{" ".join(pdbFiles)} | pdb_tidy > {outFile}'
    Plugin.runHaddock(self, 'pdb_mkensemble', args, cwd=self._getExtraPath())

  def checkEnsembleStep(self):
    ensFile, checkFile = os.path.abspath(self.getEnsembleFile()), os.path.abspath(self.getCheckFile())
    if os.path.exists(checkFile):
      os.remove(checkFile)
    Plugin.runHaddock(self, 'pdb_chkensemble', f'{ensFile} 2> {checkFile} || true', cwd=self._getExtraPath())

    if not os.path.exists(checkFile):
      raise FileNotFoundError('pdb_chkensemble did not produce a report')
    with open(checkFile) as f:
      if 'ERROR!!' in f.read():
        raise ValueError(f'pdb_chkensemble could not check the ensemble, see {checkFile}')

    for line in self.getCheckSummary():
      self.info(line)

  def getCheckSummary(self, maxPairs=5):
    with open(self.getCheckFile()) as f:
      pieces = re.split(r'(Models \d+ and \d+ differ:|Atoms in model \d+ only:)', f.read())

    diffs, curDiff, curModel = [], None, None
    for piece in pieces:
      diffMatch = re.match(r'Models (\d+) and (\d+) differ:', piece)
      onlyMatch = re.match(r'Atoms in model (\d+) only:', piece)
      if diffMatch:
        curDiff, curModel = {int(m): 0 for m in diffMatch.groups()}, None
        diffs.append(curDiff)
      elif onlyMatch:
        curModel = int(onlyMatch.group(1))
      elif curDiff is not None and curModel in curDiff:
        curDiff[curModel] += len([line for line in piece.splitlines() if line.strip()])

    if not diffs:
      return ['All the models of the ensemble have the same composition']
    summary = [f'The models of the ensemble do not have the same composition (pdb_chkensemble), '
               f'{len(diffs)} pairs of models differ:']
    for diff in diffs[:maxPairs]:
      (m1, n1), (m2, n2) = diff.items()
      summary.append(f'Models {m1} and {m2}: {n1} atom records only in model {m1}, {n2} atom records only in model {m2}')
    if len(diffs) > maxPairs:
      summary.append(f'... and {len(diffs) - maxPairs} more pairs, see {self.getCheckFile()}')
    return summary

  def createOutputStep(self):
    outStruct = AtomStruct(filename=self.getEnsembleFile())
    self._defineOutputs(outputStructure=outStruct)
    for ptr in self.inputStructs:
      self._defineSourceRelation(ptr, outStruct)

  def _validate(self):
    errors = []
    if len(self.inputStructs) < 2:
      errors.append('At least two input structures are required to build an ensemble.')
    return errors

  def _summary(self):
    if not self.isFinished():
      return ['Protocol not finished']
    summary = [f'Ensemble built from {len(self.inputStructs)} structures']
    if self.checkEnsemble.get() and os.path.exists(self.getCheckFile()):
      summary += self.getCheckSummary()
    return summary
