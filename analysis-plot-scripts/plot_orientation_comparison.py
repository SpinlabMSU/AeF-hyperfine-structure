#!/usr/bin/env python3
#!/usr/bin/env python3
### plot molecular dipole z-component as a function of E-field for two runs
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

# system imports
import math
import cmath
import sys
import os
import os.path
import re
#
import numpy as np
import matplotlib.pyplot as plt
import numpy.linalg as npla
import pandas as pd
import numba
import scipy.constants

#####
plt.rcParams.update({'font.size': 16})
plt.rc('figure', titlesize=20)
MHz_per_K = scipy.constants.k / scipy.constants.h * 1e-6

label_no="Gas Phase"
label_en="Embedded In Solid"
en_no_over=False # enable using "wrong" enabled/not if True

if len(sys.argv) < 3:
    print(f"usage: {sys.argv[0]} <dirname_deven> <dirname_nodev>")
    #exit(1)
    #dirname = r'C:\Users\nusgart\source\AeF-hyperfine-structure\output\2023-07-12-162547.3188494\devonshire_info'
    # run with devonshire potential applied
    #rundir_deven = r'C:\Users\nusgart\source\AeF-hyperfine-structure\output\2023-07-19-181153.8494779'
    rundir_deven = r'C:\Users\nusgart\source\AeF-hyperfine-structure\output\2023-07-19-183750.9272076'
    # run without devonshire potential
    #rundir_nodev = r'C:\Users\nusgart\source\AeF-hyperfine-structure\output\2023-07-17-232644.7464130'
    rundir_nodev = r'C:\Users\nusgart\source\AeF-hyperfine-structure\output\2023-07-18-185338.4873197'
if len(sys.argv) >= 5:
    rundir_deven = os.path.abspath(sys.argv[1])
    rundir_nodev = os.path.abspath(sys.argv[2])
    label_en = sys.argv[3]
    label_no = sys.argv[4]
    en_no_over = True
else:
    rundir_deven = os.path.abspath(sys.argv[1])
    rundir_nodev = os.path.abspath(sys.argv[2])

doabs = True
if len(sys.argv) > 3:
    doabs = not (sys.argv[3].lower().startswith('n'))

print(f"In-medium run: {rundir_deven}")
print(f"In-vacuum run: {rundir_nodev}")

def static_vars(**kwargs):
    def decorate(func):
        for k in kwargs:
            setattr(func, k, kwargs[k])
        return func
    return decorate

if True:
    ## this regex is intended to parse numbers matching the bnf found below
    s_nrgx = '([+-]?[0-9]+\\.?[0-9]*([eE][+-]?[0-9]+)?)'
    cplx_rgx = fr'\s*\({s_nrgx}\s*\+\s*i\s*\*{s_nrgx}\s*\)\s*'
    crgx = re.compile(cplx_rgx)
    global parse_cxx_complex
    def parse_cxx_complex(s):
        """
        Parses a complex number in the C++ format matching the following BNF (note that spaces are optional)
            <complex> ::= "(" <real> " + i * " <real> ")"
            <real> ::= <digseq> | <digitseq>.<digitseq> | [+-]<real> | <real>[eE][+-]?<digitseq>
            <digitseq> ::= <digit> | <digit><digitseq>
            <digit> ::= [0-9]
        """
        m = crgx.match(s)
        r = float(m.group(1))
        im = float(m.group(3))
        return complex(r, im)


def doscan(tdir):
    return tdir ## XXX 
    # avoid scan if either 
    date_rgx = '[0-9]+-[0-9]+-[0-9]+'
    number_rgx = '[0-9]+(.[0-9]+)?'
    srgx = fr'.*[/\]{date_rgx}-{number_rgx}([/\](devonshire_info[/\]?)?)?'
    rgx = re.compile(srgx)
    if rgx.match(tdir) != None:
        return tdir
    # otherwise, we're in the directory, need to find latest
    ### TODO actually do this
    return tdir ## do nothing for now

# was devonshire enabled?
def was_dev_en(dirname):
    #
    fnam = os.path.join(dirname, "out.log")
    f = open(fnam, 'r')
    for line in f:
        k_search = "K is" # devonshire coupling constant named K, look for enabled
        if "nmax is" in line and k_search in line:
            print(f"Found parameter line \"{line}\"")
            ldx = line.rfind(k_search) + len(k_search)

            dev_K = float(line[ldx+1:].split(' ')[0])
            
            tdx = line.find('(', ldx) + 1
            ena_text = 'enabled'
            dis_text = 'disable' # needs to be the same length as enabled, so don't use disabled
            text = line[tdx:tdx + len(ena_text)]
            if text.lower() == ena_text:
                return True, dev_K
            elif text.lower() == dis_text:
                return False, dev_K
            else:
                raise RuntimeError("Parameter line doesn't specify whether devonshire was enabled!")
    raise RuntimeError(f"Devonshire status not found in {fnam}")

def load_run_info(runpath):
    arr_Ez = []
    arr_Dz = []
    dev_en, dev_K = was_dev_en(runpath)
    dirname = runpath
    # scan for devonshire_info and use that 
    tdir = os.path.join(dirname, "devonshire_info")
    if os.path.exists(tdir) and os.path.isdir(tdir):
        dirname = tdir
    elif (tdir := os.path.join(dirname, "state_info")) and (os.path.exists(tdir) and os.path.isdir(tdir)):
        dirname = tdir
    else:
        raise RuntimeError(f"Molecular dipolar-axis output directory not found in run {runpath}")

    re_name = re.compile('info_Ez_.*\\.csv')
    trtbl = str.maketrans('i','j','() *')
    for entry in os.listdir(dirname):
        print(f"Testing entry {entry}")
        if not re_name.match(entry): continue
        fnam = os.path.join(dirname, entry)
        if not os.path.isfile(fnam): continue
        print(f'Accepted entry {entry}')
        stmp = entry.split('_')[2]
        Ez = float(stmp.replace('.csv', ''))
        print(f"Ez is {Ez}")
        dat = pd.read_csv(fnam, encoding='windows-1252')
        key = None
        for k in dat.keys():
            kl = k.lower()
            if '|dz|' in kl and 're' in kl:
                key = k
                break
        if key == None:
            raise KeyError(f'CSV {fnam} missing dz column')
        str_dz = (dat)[key][0]
        dz = float(str_dz) #parse_cxx_complex(str_dz)
        dz = dz.real
        arr_Ez.append(Ez)
        arr_Dz.append(dz)
    return arr_Ez, arr_Dz, dev_en, dev_K

# set top directory
topdir  = os.path.split(rundir_nodev)[0]
run_deven = os.path.split(rundir_deven)[1]
run_nodev = os.path.split(rundir_nodev)[1]

outdir = os.path.join(topdir, "plots", "compare_stark_mdp", run_deven + "_vs_" + run_nodev)
os.makedirs(outdir, exist_ok=True)

print(f"Outputting files to: {outdir}")
# load 
arr_Ez_en, arr_Dz_en, dev_en_en, dev_K_en = load_run_info(rundir_deven)

if not en_no_over and not dev_en_en:
    print(f"Error: devonshire wasn't actually enabled in \"enabled\" run {rundir_deven}")
    raise RuntimeError(f"devonshire not enabled in \"enabled\" run {rundir_deven}")

arr_Ez_no, arr_Dz_no, dev_en_no, dev_K_no = load_run_info(rundir_nodev)

if not en_no_over and dev_en_no:
    print(f"Error: devonshire was enabled in \"disabled\" run {rundir_nodev}")
    raise RuntimeError(f"devonshire is enabled in \"disabled\" run {rundir_nodev}")

Ez_no = np.array(arr_Ez_no)
Dz_no = np.array(arr_Dz_no)

Ez_en = np.array(arr_Ez_en)
Dz_en = np.array(arr_Dz_en)

if len(Ez_no) == len(Ez_en):
    out = open(os.path.join(outdir, "ez_dz.csv"), 'w')
    out.write('idx,Ez_en,Dz_en,Dz_no,Ez_no\n')
    for idx in range(len(Ez_no)):
        out.write(f'{idx},{Ez_en[idx]},{Dz_en[idx]},{Dz_no[idx]},{Ez_no[idx]}\n')
    out.close()
else:
    print(f"Warning: length of disabled arrays != length of enabled arrays --> no ez_dz.csv")

def f(x): return x
if doabs:
    f = abs

#fig = plt.figure(figsize=(19.5, 11.06))#3.66, 7.68))
fig = plt.figure(figsize=(19.2, 10.8))
title_text = f"Degree of Molecular Orientation along the externally-applied electric field vs Externally-applied electric field strength"#"\nrun_deven {run_deven}, run_nodev {run_nodev}"
plt.title(title_text)
plt.xlabel('Externally applied electric field strength (kV/cm)')
plt.ylabel('Degree of Molecular Orientation (unitless, 0 to 1)')
plt.plot(Ez_no / 1000, f(Dz_no), 'bo', label=label_no)
plt.plot(Ez_en / 1000, f(Dz_en), 'ro', label=label_en)
plt.tight_layout()
plt.legend()
#plt.subplots_adjust(top=0.9, bottom=0, right=1, left=0)
plt.savefig(os.path.join(outdir, 'mdz_stark_plot.png'))#, bbox_inches='tight')
plt.show()