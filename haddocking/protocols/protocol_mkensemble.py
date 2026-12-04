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

import os

from pyworkflow.protocol import params
from pyworkflow.utils import Message
from pwem.protocols import EMProtocol
from pwem.objects import AtomStruct

from pwchem.utils import pdbFromASFile

from haddocking import Plugin


class ProtMakeEnsemble(EMProtocol):
  """Builds a multi-model PDB ensemble from several structures using pdb_mkensemble
  (pdb-tools) followed by pdb_tidy. Each input structure becomes one MODEL of the
  output file, which can be used directly as a single input for HADDOCK."""
  _label = 'Make ensemble (pdb-tools)'

  def _defineParams(self, form):
    form.addSection(label=Message.LABEL_INPUT)
    form.addParam('inputStructs', params.MultiPointerParam, pointerClass='AtomStruct',
                  label='Input structures: ',
                  help='Structures to be included as models of the ensemble, in the given order. '
                       'They should have the same chains/residues numbering.')

  def _insertAllSteps(self):
    self._insertFunctionStep(self.makeEnsembleStep)
    self._insertFunctionStep(self.createOutputStep)

  def getEnsembleFile(self):
    return self._getPath('ensemble.pdb')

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
    nIn = len(self.inputStructs)
    return [f'Ensemble built from {nIn} structures'] if self.isFinished() else ['Protocol not finished']
