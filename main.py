#!/usr/bin/env python3
"""Gravity simulation experiments: animations and energy benchmark."""
import sys
from copy import deepcopy

from cases.elliptic import Elliptic
from cases.pluto_charon import PlutoCharon
from cases.assist import Assist
from cases.curve import Curve
from cases.gravassist import GravAssist

from solvers.Verlet import Verlet
from solvers.VelocityVerlet import VelocityVerlet
from solvers.Leapfrog import Leapfrog
from solvers.RK4 import RK4

from anim_gif import create_anim_gif
from experiments.energy_benchmark import run_energy_benchmark

# (CaseClass, t_final, t_step, follow_center)
EXPERIMENTS = [
    (Elliptic,    20, 0.01, False),
    (PlutoCharon, 20, 0.01, False),
    (Curve,       15, 0.01, False),
    (Assist,      10, 0.01, False),
    (GravAssist,  10, 0.01, False),
]

SOLVERS = [RK4, VelocityVerlet, Leapfrog, Verlet]


def run_animations():
    for CaseClass, t_final, t_step, follow_center in EXPERIMENTS:
        case = CaseClass()
        objects = case.get_objects()
        for SolverClass in SOLVERS:
            system = SolverClass(deepcopy(objects), t_final, t_step, follow_center)
            create_anim_gif(system, case)
            print(f'  {case.get_name()} / {SolverClass.__name__} done')


if __name__ == '__main__':
    args = set(sys.argv[1:])
    do_benchmark  = '--benchmark'  in args or not args
    do_animations = '--animations' in args or not args

    if do_benchmark:
        print('Running energy drift benchmark...')
        run_energy_benchmark()
        print('Benchmark complete.\n')

    if do_animations:
        print('Running animation experiments...')
        run_animations()
        print('All animations complete.')
