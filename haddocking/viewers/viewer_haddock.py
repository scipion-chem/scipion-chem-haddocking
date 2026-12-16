# -*- coding: utf-8 -*-
# **************************************************************************
# *
# * Authors: Judith Maestro Lopez (scipionchem@cnb.csic.es)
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
# **************************************************************************

import os
import tkinter as tk
from tkinter import ttk, filedialog

from pyworkflow.protocol import params
from pyworkflow.viewer import ProtocolViewer, View, DESKTOP_TKINTER

from pwchem.viewers import PyMolViewer

from haddocking.protocols.protocol_haddock import ProtHaddockPrediction

NO_REFERENCE_NOTE = ('No reference structure was given, so the best scoring model was used as reference. '
                     'The i-RMSD, l-RMSD, il-RMSD, Fnat, DockQ and RMSD columns measure how similar each model is '
                     'to it, not how accurate it is: the first model scores perfectly against itself.')

CAPRI_LEGEND = ('i-RMSD: backbone RMSD of the interface residues only.   l-RMSD: RMSD of the second partner after '
                'superimposing the first one, so it measures its overall placement.   il-RMSD: RMSD of the interface '
                'of the second partner.   Fnat: fraction of the contacts of the reference that the model recovers.   '
                'DockQ: 0 to 1 combination of Fnat, i-RMSD and l-RMSD.   RMSD: backbone RMSD of the whole complex.')

MODEL_COLORS = ['skyblue', 'palegreen', 'wheat', 'lightpink', 'paleyellow', 'lightblue', 'palecyan']
PARTNER_COLOR, ACTIVE_COLOR, PASSIVE_COLOR, REFERENCE_COLOR = 'grey70', 'red', 'orange', 'purple'

CAPRI_LABELS = {'caprieval_rank': 'rank', 'score': 'HADDOCK score', 'irmsd': 'i-RMSD interface',
                'lrmsd': 'l-RMSD ligand', 'ilrmsd': 'il-RMSD interf-lig', 'rmsd': 'RMSD global', 'fnat': 'Fnat',
                'dockq': 'DockQ', 'air': 'E air (restraints)', 'vdw': 'E vdw', 'elec': 'E elec',
                'desolv': 'E desolv', 'total': 'E total', 'bsa': 'BSA'}


class CapriTableView(View):
    """Window with the content of a CAPRI evaluation table (capri_ss.tsv or capri_clt.tsv), sortable by
    clicking on the column headers and exportable to csv"""

    def __init__(self, headers, rows, title='CAPRI evaluation', note=''):
        self.headers, self.rows, self.shown = headers, rows, list(rows)
        win = tk.Toplevel()
        win.wm_title(title)
        self.win = win

        row = 0
        if note:
            noteLabel = ttk.Label(win, text=note, padding=6, wraplength=900, justify='left')
            noteLabel.grid(row=row, column=0, columnspan=2, sticky='ew')
            row += 1

        top = ttk.Frame(win, padding=6)
        top.grid(row=row, column=0, sticky='ew')
        self.countVar = tk.StringVar(value=f'{len(rows)} rows')
        ttk.Label(top, textvariable=self.countVar).grid(row=0, column=0, padx=(0, 12))
        ttk.Button(top, text='Save data', command=self.saveData).grid(row=0, column=1)
        row += 1

        self.tree = ttk.Treeview(win, columns=headers, show='headings', height=min(25, max(5, len(rows))))
        for col in headers:
            label = self.getColumnLabel(col)
            self.tree.heading(col, text=label, command=lambda c=col: self.sortBy(c))
            self.tree.column(col, width=self.getColumnWidth(col, label), anchor='center', stretch=False)

        ysb = ttk.Scrollbar(win, orient=tk.VERTICAL, command=self.tree.yview)
        xsb = ttk.Scrollbar(win, orient=tk.HORIZONTAL, command=self.tree.xview)
        self.tree.configure(yscroll=ysb.set, xscroll=xsb.set)
        self.tree.grid(row=row, column=0, sticky='nsew')
        ysb.grid(row=row, column=1, sticky='ns')
        xsb.grid(row=row + 1, column=0, sticky='ew')
        win.rowconfigure(row, weight=1)
        win.columnconfigure(0, weight=1)

        self.sortReverse = {}
        self.refresh()

    def getColumnLabel(self, col):
        '''Returns a self explanatory header for a CAPRI column, keeping the raw name as column identifier'''
        name, std = (col[:-4], ' sd') if col.endswith('_std') else (col, '')
        return CAPRI_LABELS.get(name, name) + std

    def getColumnWidth(self, col, label):
        return 320 if col == 'model' else max(70, 10 * len(label))

    def refresh(self):
        self.tree.delete(*self.tree.get_children())
        for i, values in enumerate(self.shown):
            self.tree.insert('', 'end', values=values, tags=('odd' if i % 2 else 'even',))
        self.tree.tag_configure('even', background='white')
        self.tree.tag_configure('odd', background='light grey')
        self.countVar.set(f'{len(self.shown)} rows')

    def sortBy(self, col):
        idx = self.headers.index(col)
        self.sortReverse[col] = not self.sortReverse.get(col, True)
        self.shown.sort(key=lambda r: self.getSortKey(r[idx]), reverse=self.sortReverse[col])
        self.refresh()

    def getSortKey(self, value):
        try:
            return (0, float(value), '')
        except ValueError:
            return (1, 0.0, str(value))

    def saveData(self):
        oFile = filedialog.asksaveasfilename(parent=self.win, defaultextension='.csv', title='Save table')
        if oFile:
            with open(oFile, 'w') as f:
                f.write(','.join(self.headers) + '\n')
                for values in self.shown:
                    f.write(','.join(str(value) for value in values) + '\n')


class ProtHaddockPredictionViewer(ProtocolViewer):
    """Viewer of the CAPRI evaluation tables written by the caprieval modules of a HADDOCK3 run"""
    _label = 'HADDOCK prediction viewer'
    _targets = [ProtHaddockPrediction]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        form.addSection(label='CAPRI evaluation')
        capriSteps = self.protocol.getCaprievalSteps()
        form.addParam('capriStep', params.EnumParam, label='Evaluation step: ',
                      choices=capriSteps if capriSteps else ['No caprieval step found'],
                      default=max(0, len(capriSteps) - 1),
                      help='Which caprieval module of the workflow to show. HADDOCK3 writes one per caprieval step '
                           'of the configuration file, each one evaluating the models produced up to that point, so '
                           'the first ones contain many more models than the last one, which only contains the '
                           'models selected from the clusters.')
        form.addParam('showModels', params.LabelParam, label='Display models table (capri_ss.tsv): ',
                      help='Per model statistics: HADDOCK score, i-RMSD, Fnat, l-RMSD, il-RMSD, DockQ, the cluster '
                           'the model belongs to and the energy terms. Models are ranked by HADDOCK score.')
        form.addParam('showClusters', params.LabelParam, label='Display clusters table (capri_clt.tsv): ',
                      help='Per cluster statistics, with the mean and standard deviation of the metrics of the '
                           'models of each cluster. Clusters are ranked by the score of their best models.')
        self._definePymolParams(form)

    def _definePymolParams(self, form):
        form.addSection(label='PyMOL')
        form.addParam('topModels', params.IntParam, default=3, label='Number of top models: ',
                      help='How many of the output models to open, taken in order of HADDOCK score. They are all '
                           'superimposed on the first partner of the best one, so that the different placements of '
                           'the second partner can be compared directly.')
        form.addParam('showPymol', params.LabelParam, label='Display top models in PyMOL: ',
                      help='Opens the models in PyMOL. Only the best model keeps its first partner shown, the '
                           'duplicated copies of the others are hidden. The residues used to build the ambiguous '
                           'restraints are stored as named selections (active_A, passive_A, active_B, passive_B) so '
                           'they can be switched on and off, with the active ones coloured red and the passive ones '
                           'orange. If a CAPRI reference structure was given it is loaded and superimposed too.')

    def _getVisualizeDict(self):
        return {'showModels': self._showModels, 'showClusters': self._showClusters, 'showPymol': self._showPymol}

    def _showPymol(self, paramName=None):
        models = self.getTopModels()
        if not models:
            raise FileNotFoundError('No output models found. Mind that the models are only available once the '
                                    'protocol has finished and produced its output structures.')

        pmlFile = self.protocol._getExtraPath('topModels.pml')
        with open(pmlFile, 'w') as f:
            f.write(self.buildPmlStr(models))
        return [PyMolViewer(project=self.getProject())._visualize(pmlFile)[0]]

    def getTopModels(self):
        '''Returns [(objectName, modelFile)] of the best scoring output models, best first'''
        outSet = getattr(self.protocol, 'outputStructures', None)
        if outSet is None:
            return []

        scored = []
        for item in outSet:
            score = getattr(item, 'HaddockScore', None)
            scored.append((score.get() if score else 0.0, item.getFileName()))

        scored.sort(key=lambda scoreFile: scoreFile[0])
        return [(f'rank{i}_{os.path.basename(mFile).replace(".pdb", "")}', os.path.abspath(mFile))
                for i, (score, mFile) in enumerate(scored[:max(1, self.topModels.get())], start=1)]

    def buildPmlStr(self, models):
        bestName = models[0][0]
        lines = [f'load {mFile}, {mName}' for mName, mFile in models]

        reference = self.protocol.getReferenceFile()
        if reference and os.path.exists(reference):
            lines.append(f'load {reference}, reference')

        lines += ['hide everything', 'show cartoon', 'bg_color white',
                  f'color {PARTNER_COLOR}, chain A']
        for i, (mName, _) in enumerate(models):
            lines.append(f'color {MODEL_COLORS[i % len(MODEL_COLORS)]}, {mName} and chain B')
            if mName != bestName:
                lines += [f'align {mName} and chain A, {bestName} and chain A', f'hide cartoon, {mName} and chain A']

        if reference and os.path.exists(reference):
            lines += [f'align reference and chain A, {bestName} and chain A',
                      f'color {REFERENCE_COLOR}, reference and chain B', 'hide cartoon, reference and chain A']

        lines += self.getRestraintSelectionLines()
        lines += ['delete _align*', 'deselect', f'orient {bestName}']
        return '\n'.join(lines) + '\n'

    def getRestraintSelectionLines(self):
        '''Named selections with the residues used to build the ambiguous restraints, coloured by kind'''
        lines, colors = [], {'active': ACTIVE_COLOR, 'passive': PASSIVE_COLOR}
        for segId, kinds in self.protocol.getRestraintResidues().items():
            for kind, resNums in kinds.items():
                if resNums:
                    selName = f'{kind}_{segId}'
                    resStr = '+'.join(str(resNum) for resNum in resNums)
                    lines += [f'select {selName}, chain {segId} and resi {resStr}',
                              f'color {colors[kind]}, {selName}',
                              f'show sticks, {selName} and not (name C+N+O)']
        return lines

    def _showModels(self, paramName=None):
        return self._showCapriTable('capri_ss.tsv', 'Models')

    def _showClusters(self, paramName=None):
        return self._showCapriTable('capri_clt.tsv', 'Clusters')

    def _showCapriTable(self, fileName, kind):
        capriDir = self.getCapriDir()
        tableFile = os.path.join(capriDir, fileName)
        if not os.path.exists(tableFile):
            raise FileNotFoundError(f'{fileName} not found in {capriDir}. Mind that {fileName} is only written if '
                                    f'the caprieval module finished successfully.')

        headers, rows = self.parseCapriTable(tableFile)
        title = f'{kind} - {os.path.basename(capriDir)} - {self.protocol.getObjLabel()}'
        note = f'{self.getReferenceNote(capriDir)}\n\n{CAPRI_LEGEND}'
        return [CapriTableView(headers, rows, title=title, note=note)]

    def getCapriDir(self):
        capriSteps = self.protocol.getCaprievalSteps()
        if not capriSteps:
            raise FileNotFoundError(f'No caprieval directory found in {self.protocol.getRunDir()}. Add a CAPRI '
                                    f'evaluation step to the workflow to get the evaluation tables.')
        return self.protocol.getCaprievalDir(capriSteps[self.capriStep.get()])

    def getReferenceNote(self, capriDir):
        reference = self.protocol.getCapriReference(capriDir)
        if reference:
            return f'Reference structure: {reference}'
        return NO_REFERENCE_NOTE

    def parseCapriTable(self, tableFile):
        rows = []
        with open(tableFile) as f:
            for line in f:
                line = line.strip()
                if line and not line.startswith('#'):
                    rows.append(line.split('\t'))
        return (rows[0], rows[1:]) if rows else ([], [])
