"""Steady state of the published Curien.psc vs the research copy Curien_et_al_2009_def."""

import contextlib
import io
from pathlib import Path

import pysces

HERE = Path(__file__).resolve().parent
NAMES = {
    'AspP': 'Aspartyl_Phosphate',
    'ASA': 'Aspartate_Semialdehyde',
    'Hser': 'Homoserine',
    'PHser': 'Phosphohomoserine',
    'Thr': 'Threonine',
    'Ile': 'Isoleucine',
    'Lys': 'Lysine',
}

mods = {}
for name in ('Curien', 'Curien_et_al_2009_def'):
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(name, dir=str(HERE / 'models'))
        mod.SetQuiet()
        mod.doState()
    mods[name] = mod
pub, old = mods['Curien'], mods['Curien_et_al_2009_def']
print('reactions equal:', sorted(pub.reactions) == sorted(old.reactions))
worst = max(
    abs(getattr(pub, 'J_' + r) - getattr(old, 'J_' + r)) / abs(getattr(old, 'J_' + r))
    for r in pub.reactions
)
print(f'fluxes: largest relative difference {worst:.1e}')
worst = max(
    abs(getattr(pub, s + '_ss') - getattr(old, NAMES[s] + '_ss'))
    / abs(getattr(old, NAMES[s] + '_ss'))
    for s in pub.species
)
print(f'species: largest relative difference {worst:.1e}')
