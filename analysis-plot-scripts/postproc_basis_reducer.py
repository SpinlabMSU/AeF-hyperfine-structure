#!/usr/bin/env python3
## postproc_basis_reducer.py -- collates the output of .
# This file is part of the AeF-hyperfine-structure program. 
    
# AeF-hyperfine-structure is free software: you can redistribute it and/or
# modify it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or 
# (at your option) any later version.

# AeF-hyperfine-structure is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for
# more details.

# You should have received a copy of the GNU General Public License along with
# AeF-hyperfine-structure. If not, see <https://www.gnu.org/licenses/>.
### Triangular_state_plotter
# system imports
import numpy as np
import openpyxl
import openpyxl.styles
import openpyxl.worksheet
import openpyxl.worksheet.worksheet
import pandas as pd
import aef_run
import scipy.constants as const
import argparse
import sys
import os

import unit_scaler


## arg parser
argp = argparse.ArgumentParser(prog="postproc_basis_reducer",
                               description="Collates ")

argp.add_argument(
    '-l', '--load',
    default='.',
    help = 'Path to the output run directory')

argp.add_argument(
    '-e', '--Ez',
    type=float)

argp.add_argument(
    '--Ez_scale',
    choices=unit_scaler.scale_map.keys())

argp.add_argument(
    '-b', '--Bz',
    type=float)

argp.add_argument(
    '--By',
    type=float)

argp.add_argument(
    '--Bx',
    type=float)

argp.add_argument(
    '-o', '--output')

argp.add_argument('-r', '--rbasis_size', type=int, default=48)
### settings
args = argp.parse_args(sys.argv)
run = aef_run.aef_run(args.load)

e_set = False
b_set = False
Ez_scale = 1
Ez = 0
Bx = 0
By = 0
Bz = 0
rbasis_size = 48

def format_rbasis_name(E_field, B_x=0, B_y=0, B_z=0, B_field_specified=False):
    """
    Formats a 
    """
    if not B_field_specified:
        return f"{E_field}"
    else:
        return f"E_{E_field}_B_{B_x}_{B_y}_{B_z}"
###
tsn_file_bases = (
    'A',
    'B',
    'f',
    'mag',
    'magsq'
)

def get_tsn_file_names(mpole, opnam):
    """
    Get the file names of a transition operator
    """
    return (f'{mpole}_{opnam}_{i}.csv')


sph_tens_map = {
    'd1t' : 's-',
    'd10' : 'pi',
    'd11' : 's+'
}

def make_op_list():
    oplst = []
    for mpole in ('E1', 'M1'):
        for sph_tens in ('d1t', 'd10', 'd11'):
            oplst.insert((mpole, sph_tens, f'{mpole}_{sph_tens}'))
    return oplst

def make_cover_sheet(run:aef_run.aef_run, ifo, sheet:openpyxl.worksheet.worksheet.Worksheet):
    run_name = run.run
    run_loc = run.path
    em_line = 'Zeeman Line' if run.is_zeeman() else 'Stark Line'

    cell_table = [
        ('Parameter', 'Value', 'Unit', 'Notes'),
        ('Run #', run_name),
        ('Run Location', run_loc)
        ('CLI arguments', run.strargs),
        ('Coeff Set', run.coeff_set),
        ('Parameter Line', run.param_line),
        ('nmax', run.nmax, 'hbar'),
        ('calc_E_z', run.calc_E_z, 'MHz/D'),
        ('K', run.dev_K * const.Planck / const.Boltzmann, 'K')
        ('K', run.dev_K, 'MHz'),
        ('Dev En', 'TRUE' if run.dev_en else 'FALSE'),
    ]

    for idxRow in range(len(cell_table)):
        row = cell_table(row)
        for col in range(len(row)):
            cell = sheet.cell(row, col, row[col])
            #cell.alignment = openpyxl.styles.Alignment(horizontal='center')
    return sheet

def make_excel_file(run:aef_run.aef_run, fname, csvlist:list[pd.DataFrame]):
    xlwr = pd.ExcelWriter(fname, engine="openpyxl")
    workbook:openpyxl.Workbook = xlwr.book
    # Write the cover sheet
    sheet = workbook.create_sheet("Cover Sheet", 0)
    make_cover_sheet(run, {}, sheet)
    # 
    for (csv_path, sheetname) in csvlist:
        csv = pd.read_csv(csv_path)
        csv.to_excel(xlwr, sheet_name = sheetname, header=True, index=False)

## arg parser

if args.Ez is not None:
    e_set = True
    Ez = args.Ez
if args.Bx is not None:
    b_set = True
    Bx = args.Bx
if args.By is not None:
    b_set = True
    By = args.By
if args.Bz is not None:
    b_set = True
    Bz = args.Bz

if args.rbasis_size is not None:
    rbasis_size = args.rbasis_size

#
dname = os.path.join('reduced', f"{rbasis_size}")
dname = os.path.join(dname, 
     format_rbasis_name(Ez, Bx, By, Bz, b_set))

## get dir
dname = os.path.join(run.path, dname)