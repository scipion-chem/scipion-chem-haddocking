import os
from pyworkflow.viewer import ProtocolViewer, DESKTOP_TKINTER
from pyworkflow.protocol import params
from pwchem.viewers.viewers_data import PyMolViewer
from haddocking.protocols.protocol_mkensemble import ProtMakeEnsemble

INPUT_COLORS = ['marine', 'salmon', 'limegreen', 'orange', 'violet', 'cyan', 'yellow', 'pink', 'teal', 'wheat']
ENSEMBLE_COLOR = 'gray70'


class ProtMakeEnsembleViewer(ProtocolViewer):
    _label = 'Make ensemble viewer'
    _targets = [ProtMakeEnsemble]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='Ensemble visualization')
        form.addParam('superimpose', params.BooleanParam, default=True, label='Superimpose the structures: ',
                      help='Only for visualization, the files are not modified. The inputs and the models of the '
                           'ensemble are aligned onto the first input structure (sequence based alignment). '
                           'pdb_mkensemble does not superimpose the models, so if they come from different '
                           'predictions they are placed in different positions of the space.')
        form.addParam('showAll', params.LabelParam, label='Open inputs and ensemble in PyMOL: ',
                      help='Each input structure is loaded as an object (input_1, input_2...) together with the '
                           'ensemble, whose models are displayed superimposed. All of them are shown as cartoon '
                           'and can be toggled from the PyMOL object panel.')
        form.addParam('showInputs', params.LabelParam, label='Open only the inputs in PyMOL: ',
                      help='Each input structure is loaded as a separate colored object (input_1, input_2...).')
        form.addParam('showEnsemble', params.LabelParam, label='Open only the ensemble in PyMOL: ',
                      help='The ensemble is loaded as one object with one state per model, all of them displayed '
                           'superimposed.')

    def _getVisualizeDict(self):
        return {
            'showAll': self._showAll,
            'showInputs': self._showInputs,
            'showEnsemble': self._showEnsemble
        }

    def _showAll(self, paramName=None):
        return self._openPyMol('ensemble_all.pml', True, True)

    def _showInputs(self, paramName=None):
        return self._openPyMol('ensemble_inputs.pml', True, False)

    def _showEnsemble(self, paramName=None):
        return self._openPyMol('ensemble_only.pml', False, True)

    def _getInputFiles(self):
        inFiles = [os.path.abspath(self.protocol.getModelFile(i + 1)) for i in range(self.getNModels())]
        for inFile in inFiles:
            if not os.path.exists(inFile):
                raise FileNotFoundError(f'Input model not found: {inFile}. Please, run the protocol again.')
        return inFiles

    def _getEnsembleFile(self):
        ensFile = os.path.abspath(self.protocol.getEnsembleFile())
        if not os.path.exists(ensFile):
            raise FileNotFoundError(f'Ensemble file not found: {ensFile}. Please, run the protocol again.')
        return ensFile

    def _getPmlLines(self, withInputs, withEnsemble):
        lines = []
        if withInputs:
            for i, inFile in enumerate(self._getInputFiles()):
                lines.append(f'load {inFile}, input_{i + 1}')
        if withEnsemble:
            lines.append(f'load {self._getEnsembleFile()}, ensemble')

        superimpose = self.superimpose.get()
        refName = 'input_1' if withInputs else 'ens_0001'
        if withEnsemble and superimpose:
            lines += ['split_states ensemble, prefix=ens_', 'delete ensemble']
            lines += [f'align ens_{i + 1:04d}, {refName}' for i in range(1, self.getNModels())]
        if withInputs and superimpose:
            lines += [f'align input_{i + 1}, input_1' for i in range(1, self.getNModels())]

        lines += ['hide everything', 'dss', 'show cartoon']
        if withInputs:
            for i in range(self.getNModels()):
                lines.append(f'color {INPUT_COLORS[i % len(INPUT_COLORS)]}, input_{i + 1}')
        if withEnsemble and superimpose:
            lines += [f'color {ENSEMBLE_COLOR}, ens_*', 'group ensemble, ens_*']
        elif withEnsemble:
            lines += [f'color {ENSEMBLE_COLOR}, ensemble', 'set all_states, on, ensemble']
        if withEnsemble and withInputs:
            lines.append('disable ensemble')
        lines.append('zoom')
        return lines

    def getNModels(self):
        return len(self.protocol.inputStructs)

    def _openPyMol(self, pmlName, withInputs, withEnsemble):
        pmlFile = os.path.abspath(self.protocol._getExtraPath(pmlName))
        with open(pmlFile, 'w') as f:
            f.write('\n'.join(self._getPmlLines(withInputs, withEnsemble)) + '\n')

        return PyMolViewer(project=self.getProject())._visualize(pmlFile, cwd=os.path.dirname(pmlFile))
