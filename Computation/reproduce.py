from pathlib import Path
import subprocess
import argparse
import sys
import runpy

base=Path(__file__).resolve().parent

def script(name):
    runpy.run_path(str(base/name),run_name='__main__')

def matlab(job):
    subprocess.run([options.matlab,'-batch',job],cwd=base,check=True)

parser=argparse.ArgumentParser()
parser.add_argument('action',choices=['prepare','summaries','model','physical','screening','mesh','extension','full','figures'])
parser.add_argument('--matlab',default='matlab')
options=parser.parse_args()
if options.action in ('prepare','full'):
    script('code/external/extract_laser.py')
    script('code/external/prepare_laser_data.py')
    script('code/midas/prepare_midas.py')
if options.action in ('model','full'):
    matlab("run_project('model')")
    script('Coupling/sand_extension.py')
if options.action in ('physical','full'):
    matlab("run_project('physical')")
if options.action in ('screening','full'):
    matlab("run_project('screening')")
if options.action in ('mesh','full'):
    matlab("run_project('mesh')")
if options.action in ('summaries','full'):
    matlab("run_project('summaries')")
    script('code/summarize_core.py')
    script('code/signed_reactions.py')
    script('code/external/summarize_external.py')
    script('code/midas/summarize_midas.py')
    script('code/midas/orient_moments.py')
    script('h3/code/mesh_comparison.py')
    script('Coupling/grouped_states.py')
    script('Coupling/compare.py')
    script('Coupling/physical.py')
if options.action in ('extension','full'):
    subprocess.run([sys.executable,str(base.parent/'Additional_Analyses/sand_design.py')],cwd=base,check=True)
if options.action in ('summaries','extension','full'):
    script('../Additional_Analyses/coupling_bounds.py')
    script('../Additional_Analyses/coupling_shift.py')
    script('../Additional_Analyses/peak_bounds.py')
if options.action=='figures':
    matlab("draw_figures")
