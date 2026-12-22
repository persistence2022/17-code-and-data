import argparse
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
EXTRA = BASE.parent / 'Additional_Analyses'


def script(name, *args):
    subprocess.run([sys.executable, str(BASE / name), *args], cwd=BASE, check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'summaries', 'model', 'physical',
                                          'screening', 'mesh', 'extension', 'additional',
                                          'resolution', 'full', 'figures'])
    parser.add_argument('--matlab', default='matlab')
    parser.add_argument('--workers', type=int, default=2, choices=range(1, 5))
    options = parser.parse_args()
    action = options.action

    def matlab(job):
        subprocess.run([options.matlab, '-batch', job], cwd=BASE, check=True)

    if action in ('prepare', 'full'):
        script('code/external/extract_laser.py')
        script('code/external/prepare_laser_data.py')
        script('code/midas/prepare_midas.py')
    if action in ('model', 'full'):
        matlab("run_project('model')")
        script('Coupling/sand_extension.py')
    for stage in ('physical', 'screening', 'mesh'):
        if action in (stage, 'full'):
            matlab(f"run_project('{stage}')")
    if action in ('resolution', 'mesh', 'full'):
        matlab("addpath('../Additional_Analyses'); peak_resolution")
    if action == 'resolution':
        script(EXTRA / 'partial_response.py')
    if action in ('summaries', 'full'):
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
    if action in ('extension', 'full'):
        script(EXTRA / 'sand_design.py')
        for program in ('threshold_states.py', 'diameter_series.py'):
            script(EXTRA / program, '--workers', str(options.workers))
    if action in ('additional', 'summaries', 'extension', 'full'):
        for program in ('coupling_bounds.py', 'coupling_shift.py', 'peak_bounds.py',
                        'ranking.py', 'local_updates.py', 'series_comparison.py',
                        'gauge_sensitivity.py', 'interpolated.py', 'decision_policy.py',
                        'paired_shifts.py', 'partial_response.py', 'screening_response.py'):
            script(EXTRA / program)
    if action == 'figures':
        matlab('draw_figures')


if __name__ == '__main__':
    main()

