"""Locations used by the virtual-lab scripts (l4-e1-parsac), so that every script runs from any folder.

Scripts in sub-folders start with
    import os, sys; _h = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_h, os.path.dirname(_h)]; import paths
which puts the virtual_lab root (lab.py, make0d.py) on the import path."""
import os, sys

VL = os.path.dirname(os.path.abspath(__file__))                 # tools/virtual_lab
REPO = os.path.abspath(os.path.join(VL, '..', '..'))            # l4-e1-parsac
if VL not in sys.path:
    sys.path.insert(0, VL)


def setup(name, station='L4'):
    """Repository GOTM fabm yaml: setup('v4') -> setups/L4/fabm_v4.yaml."""
    return os.path.join(REPO, 'setups', station, f'fabm_{name}.yaml')


def group(name, station='L4'):
    """Group definition outside the variants: group('M1_karenia') -> setups/L4/groups/M1_karenia.yaml."""
    return os.path.join(REPO, 'setups', station, 'groups', f'{name}.yaml')


V4 = setup('v4')
