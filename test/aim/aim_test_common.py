# Copyright (C) 2026 Eric C. Brown
"""Shared helpers of the AIM export tests: option parsing, one LSDalton run and WFX block parsing.

The tests are started by CTest as

    python test --binary-dir=<directory of lsdalton.x> --work-dir=<work directory> --verbose

and can also be started by hand with LSDALTON_EXE pointing to the lsdalton wrapper script.
"""

import os
import re
import shutil
import subprocess

# The identity every energy-term manifest of this exporter carries, and the names of its terms in order.
MANIFEST_IDENTITY = (
    'total = nuclear_repulsion + one_electron + two_electron + exchange_correlation + dispersion'
    ' + admm_exchange_correction + pcm_polarization + frame_embedding'
)
MANIFEST_NAMES = (
    'total',
    'nuclear_repulsion',
    'one_electron',
    'two_electron',
    'exchange_correlation',
    'dispersion',
    'admm_exchange_correction',
    'pcm_polarization',
    'frame_embedding',
)


def parse_options(argv):
    """Return the --binary-dir and --work-dir values (empty strings when absent)."""
    opts = {'binary_dir': '', 'work_dir': ''}
    for arg in argv[1:]:
        if arg.startswith('--binary-dir='):
            opts['binary_dir'] = arg.split('=', 1)[1]
        elif arg.startswith('--work-dir='):
            opts['work_dir'] = arg.split('=', 1)[1]
    return opts


def lsdalton_script(here, opts):
    """The lsdalton wrapper script: LSDALTON_EXE, else next to lsdalton.x, else the default build tree."""
    exe = os.environ.get('LSDALTON_EXE', '')
    if exe:
        return exe
    if opts['binary_dir']:
        return os.path.join(opts['binary_dir'], 'lsdalton')
    return os.path.abspath(os.path.join(here, '..', '..', '..', 'build', 'bin', 'lsdalton'))


def run_lsdalton(here, opts, dal, mol, stem, flags=('-wfx', '-aimh5'), env_extra=None):
    """Run one LSDalton job with its scratch directory inside the work directory.

    Returns (completed process, text of the output file, work directory).
    The export lands in the work directory as <stem>.wfx and <stem>.aimh5.
    """
    work_dir = opts['work_dir'] or os.getcwd()
    os.makedirs(work_dir, exist_ok=True)
    scratch = os.path.join(work_dir, 'scratch')
    os.makedirs(scratch, exist_ok=True)

    env = os.environ.copy()
    env['LSDALTON_AIM_EXPORT_DIR'] = work_dir
    env['LSDALTON_AIM_EXPORT_STEM'] = stem
    if env_extra:
        env.update(env_extra)

    # The lsdalton script takes the input files relative to the directory it runs in.
    for name in (dal, mol):
        shutil.copy(os.path.join(here, name), os.path.join(work_dir, name))
    cmd = [lsdalton_script(here, opts), '-t', scratch, '-noarch'] + list(flags) + [dal, mol]
    proc = subprocess.run(cmd, cwd=work_dir, env=env, text=True, capture_output=True)

    out_text = ''
    for name in ('%s_%s.out' % (os.path.splitext(dal)[0], os.path.splitext(mol)[0]),
                 '%s.out' % os.path.splitext(dal)[0]):
        path = os.path.join(work_dir, name)
        if os.path.isfile(path):
            with open(path, 'r', encoding='utf-8', errors='replace') as f:
                out_text = f.read()
            break
    return proc, out_text, work_dir


def text(value):
    """A string read from HDF5 as str: h5py returns fixed-length strings as bytes."""
    return value.decode('utf-8') if isinstance(value, bytes) else str(value)


def wfx_block(text, tag):
    """The lines between <tag> and </tag> of a WFX file, stripped; None when the tag is absent."""
    m = re.search(r'<%s>\n(.*?)</%s>' % (re.escape(tag), re.escape(tag)), text, re.S)
    if not m:
        return None
    return [line.strip() for line in m.group(1).splitlines() if line.strip()]


def wfx_manifest(text):
    """Parse <AIM Native Energy Terms>: (state, identity, [(name, value), ...]); None when absent."""
    lines = wfx_block(text, 'AIM Native Energy Terms')
    if lines is None:
        return None
    state = identity = ''
    terms = []
    for line in lines:
        key, _, rest = line.partition(' ')
        if key == 'STATE':
            state = rest.strip()
        elif key == 'IDENTITY':
            identity = rest.strip()
        else:
            terms.append((key, float(rest)))
    return state, identity, terms


def check_manifest(fail, text, expect_energy, label):
    """Check the manifest of a WFX against the identity, the exported energy and the printed SCF energy.

    fail(message) is called for every violation; returns the dict of term values (empty when absent).
    """
    parsed = wfx_manifest(text)
    if parsed is None:
        fail('%s: <AIM Native Energy Terms> is missing' % label)
        return {}
    state, identity, terms = parsed
    if state != 'SCF':
        fail('%s: manifest STATE is %r, expected SCF' % (label, state))
    if identity != MANIFEST_IDENTITY:
        fail('%s: manifest IDENTITY differs from the documented identity: %r' % (label, identity))
    names = tuple(name for name, _ in terms)
    if names != MANIFEST_NAMES:
        fail('%s: manifest names %r differ from %r' % (label, names, MANIFEST_NAMES))
        return {}
    values = dict(terms)
    summed = sum(values[n] for n in MANIFEST_NAMES[1:])
    scale = max(1.0, abs(values['total']))
    if abs(summed - values['total']) > 1.0e-10 * scale:
        fail('%s: terms add up to %.15f, total is %.15f' % (label, summed, values['total']))
    if abs(values['total'] - expect_energy) > 1.0e-9 * scale:
        fail('%s: manifest total %.12f differs from the SCF energy %.12f' % (label, values['total'], expect_energy))
    m = re.search(r'<Energy = T \+ Vne \+ Vee \+ Vnn>\n\s*(\S+)', text)
    if not m:
        fail('%s: <Energy> is missing' % label)
    elif abs(float(m.group(1)) - values['total']) > 1.0e-10 * scale:
        fail('%s: <Energy> %s is not the manifest total %.15f' % (label, m.group(1), values['total']))
    return values


def printed_energy(out_text, kind='HF'):
    """The final SCF energy printed by LSDalton ('Final HF energy' or 'Final DFT energy')."""
    m = re.search(r'Final %s energy:\s+(-?\d+\.\d+)' % kind, out_text)
    return float(m.group(1)) if m else None
