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

from haddocking.protocols.protocol_haddock import ProtHaddockPrediction

NO_REFERENCE_NOTE = ('No reference structure was given, so the best scoring model was used as reference. '
                     'The i-RMSD, l-RMSD, il-RMSD, Fnat, DockQ and RMSD columns measure how similar each model is '
                     'to it, not how accurate it is: the first model scores perfectly against itself.')

CAPRI_LEGEND = ('i-RMSD: backbone RMSD of the interface residues only.   l-RMSD: RMSD of the second partner after '
                'superimposing the first one, so it measures its overall placement.   il-RMSD: RMSD of the interface '
                'of the second partner.   Fnat: fraction of the contacts of the reference that the model recovers.   '
                'DockQ: 0 to 1 combination of Fnat, i-RMSD and l-RMSD.   RMSD: backbone RMSD of the whole complex.')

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

    def _getVisualizeDict(self):
        return {'showModels': self._showModels, 'showClusters': self._showClusters}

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
