#!/usr/bin/env python3
"""Sigma input/model staging only. run_simc_tree owns all native execution.

The ordinary launcher holds the dedicated-tree lock across staging and runs.
Initial provisioning reads committed Git objects, never the working installation.
"""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import sys
import tarfile
import tempfile
import zipfile

REPO = Path(__file__).resolve().parents[1]
MANIFEST = Path(__file__).with_name('ksigma0_inputs_manifest.json')
MANIFEST_SHA = '4b795a56666b96986f135f54917e4f4c377f76740204d0afa5c016140c15e5ef'
CSV_SHA = '02773236a846d0d8512c8204c889f880f9f4c322f8117648add20266c0332b6d'
MAX_MEMBER = 16 * 1024 * 1024
MAX_ARCHIVE = 128 * 1024 * 1024
STAGE = {'physics_iterate.f': 'physics_iterate.f', 'par.pl': 'par.pl',
         'mc_shms_hut.f': 'shms/mc_shms_hut.f',
         'recon_hcana.C': 'recon_hcana/recon_hcana.C',
         'recon_hcana.h': 'recon_hcana/recon_hcana.h'}

ARCHIVED_DESTRUCTOR = (
    b'recon_hcana::~recon_hcana() {\n'
    b'\tif (mTree) {\n\t\tdelete mTree;\n\t}\n'
    b'\tif (mNewTree) {\n\t\tdelete mNewTree;\n\t}\n}\n'
)
FILE_OWNED_DESTRUCTOR = b'recon_hcana::~recon_hcana() = default;\n'
REFERENCE_COMMIT = '641b8c07182fd045fd8a5c007cdc1b71a418f3ce'
REFERENCE_URL = 'https://github.com/trottar/simc_gfortran.git'
REFERENCE_REF = 'LTSep_Analysis_2024_kaon_xsects'

class AdmissionError(ValueError):
    pass


def require(ok, message):
    if not ok:
        raise AdmissionError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def relative(name):
    require(isinstance(name, str) and name and '\\' not in name and
            not re.search(r'[:\x00-\x1f]', name), 'unsafe relative path')
    p = PurePosixPath(name)
    require(not p.is_absolute() and all(x not in ('', '.', '..') for x in name.split('/')),
            'unsafe relative path: ' + name)
    return p


def contains(parent, child):
    return parent == child or parent in child.parents


def disjoint(a, b):
    require(not contains(a, b) and not contains(b, a), 'overlapping protected/private roots')


def load_manifest():
    require(file_hash(MANIFEST) == MANIFEST_SHA, 'reviewed manifest hash mismatch')
    data = json.loads(MANIFEST.read_text())
    require(len(data['settings']) == 25, 'reviewed 25-setting inventory missing')
    return data


def select(data, stems):
    require(stems and len(set(stems)) == len(stems), 'empty/duplicate settings')
    lookup = {s['canonical_stem']: s for s in data['settings']}
    require(all(s in lookup for s in stems), 'unknown setting (including Right/low)')
    return [lookup[s] for s in stems]


def validate_input(raw, setting_raw, data):
    values = {}
    for line in raw.decode('ascii').splitlines():
        line = line.split(';', 1)[0].strip()
        match = re.fullmatch(r'([\w%()]+)\s*=\s*([-+\d.eEdD]+)', line)
        if match:
            key, value = match.groups()
            require(key.lower() not in values, 'duplicate input key')
            values[key.lower()] = float(value.replace('D', 'e').replace('d', 'e'))
    for key, expected in data['flags'].items():
        require(values.get(key.lower()) == expected, 'wrong input flag: ' + key)
    settings = json.loads(setting_raw)
    for key, expected in data['flags'].items():
        if key in settings['program_settings']:
            require(settings['program_settings'][key] == expected, 'wrong settings flag: ' + key)
    require(settings['recon_hcana_settings'] == {'mode': 'kaon', 'hadron_mass': 0.493677},
            'incompatible reconstruction settings')


def archive_payloads(archive, data):
    """Admit outer bytes before opening; bound and hash every consumed member."""
    require(file_hash(archive) == data['sha256'], 'archive SHA256 mismatch')
    payloads = {}
    with zipfile.ZipFile(archive) as z:
        infos = z.infolist()
        require(len(infos) <= 2000, 'archive inventory bound')
        names = [i.filename for i in infos]
        require(len(set(names)) == len(names), 'duplicate archive member')
        require(sum(i.file_size for i in infos) <= MAX_ARCHIVE, 'archive size bound')
        for i in infos:
            relative(i.filename.rstrip('/'))
            mode = i.external_attr >> 16
            require(not stat.S_ISLNK(mode) and (not stat.S_IFMT(mode) or
                    stat.S_ISREG(mode) or stat.S_ISDIR(mode)), 'nonregular archive member')
            require(not i.flag_bits & 1 and i.file_size <= MAX_MEMBER, 'archive member bound/encryption')

        def read(name, expected):
            require(name in names and not z.getinfo(name).is_dir(), 'missing member: ' + name)
            with z.open(name) as stream:
                b = stream.read(MAX_MEMBER + 1)
            require(len(b) <= MAX_MEMBER and digest(b) == expected, 'member hash mismatch: ' + name)
            payloads[name] = b
            return b

        # All 25 are admitted, even for one selected attempt. Historical reports
        # are verified provenance only; they are never staged as fresh output.
        for s in data['settings']:
            inp = read(s['input_member'], s['input_sha256'])
            cfg = read(s['settings_member'], s['settings_sha256'])
            read(s['historical_hist_member'], s['historical_hist_sha256'])
            validate_input(inp, cfg, data)
            prefix = s['settings_member'].rsplit('/', 1)[0] + '/'
            for name, spec in data['common_sources'].items():
                read(prefix + name, spec['archive_sha256'])
            for name, expected in data['common_tables'].items():
                read(prefix + name, expected)
    return payloads


def reconstruction_macro(raw, expected):
    require(digest(raw) == expected, 'archived reconstruction macro hash mismatch')
    require(raw.count(ARCHIVED_DESTRUCTOR) == 1, 'archived tree destructor does not match')
    # Process() leaves both trees owned by its local TFiles.
    return raw.replace(ARCHIVED_DESTRUCTOR, FILE_OWNED_DESTRUCTOR, 1)



def safe_tree(root, output=None):
    """Allow internal native aliases (including CTP), reject escaping writes."""
    root = root.resolve()
    for path in root.rglob('*'):
        if path == root / 'OUTPUTS' and path.is_symlink() and output is not None:
            require(path.resolve() == output.resolve() and output.is_dir(), 'unadmitted OUTPUTS link')
            continue
        require(contains(root, path.resolve()), 'escaping write target: ' + str(path))
        if path.is_file():
            require(path.stat().st_nlink == 1, 'shared hardlink: ' + str(path))
        else:
            require(path.is_dir() or path.is_symlink(), 'nonregular tree entry')


def writable(root, name):
    path = root / str(relative(name))
    require(contains(root, path.resolve()), 'escaping write target: ' + name)
    require(not path.is_symlink(), 'staged target is an alias: ' + name)
    if path.exists():
        require(path.is_file() and path.stat().st_nlink == 1, 'shared staged file')
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def provision(root, source, output=None):
    marker = root / '.kaonlt-sigma0.json'
    if marker.exists():
        require(json.loads(marker.read_text()) == {'commit': REFERENCE_COMMIT,
                'channel': 'sigma0'}, 'incompatible Sigma tree')
        require(root.stat().st_uid == os.getuid(), 'Sigma tree owner mismatch')
        safe_tree(root, output)
        return
    require(not root.exists() or not any(root.iterdir()), 'not a Sigma-owned tree')
    # Git archive consumes the exact pin, including committed file modes/aliases.
    try:
        raw = subprocess.check_output(['git', '-C', str(source), 'archive', REFERENCE_COMMIT],
                                      stderr=subprocess.PIPE)
    except subprocess.CalledProcessError:
        # Only a missing pin selects provisioning from the established reference.
        # Never fetch into or otherwise modify the configured installation.
        present = subprocess.run(['git', '-C', str(source), 'cat-file', '-e',
                                  REFERENCE_COMMIT + '^{commit}'],
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if present.returncode == 0:
            raise
        print('Sigma SIMC pin unavailable locally; provisioning from ' + REFERENCE_REF, file=sys.stderr)
        with tempfile.TemporaryDirectory(prefix='ksigma0-source-') as directory:
            reference = Path(directory) / 'simc.git'
            subprocess.run(['git', 'clone', '--bare', '--single-branch', '--no-tags',
                            '--branch', REFERENCE_REF, REFERENCE_URL, str(reference)], check=True)
            raw = subprocess.check_output(['git', '-C', str(reference), 'archive', REFERENCE_COMMIT])
    with tarfile.open(fileobj=io.BytesIO(raw)) as archive:
        members = archive.getmembers()
        for member in members:
            relative(member.name.rstrip('/'))
            require(member.isfile() or member.isdir() or member.issym(), 'unsupported Git entry')
            if member.issym():
                target = root / member.name
                require(contains(root, (target.parent / member.linkname).resolve()), 'escaping Git alias')
        root.mkdir(parents=True, exist_ok=True)
        # No extractall: validate each destination and materialize aliases last.
        for member in members:
            path = root / member.name
            if member.isdir():
                path.mkdir(parents=True, exist_ok=True)
            elif member.isfile():
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(archive.extractfile(member).read())
                path.chmod(member.mode & 0o777)
        for member in members:
            if member.issym():
                (root / member.name).symlink_to(member.linkname)
    safe_tree(root)
    marker.write_text(json.dumps({'commit': REFERENCE_COMMIT, 'channel': 'sigma0'}) + '\n')


def settings_for(epsilon, q2, w):
    data = load_manifest()
    settings = [s for s in data['settings'] if s['epsilon'] == epsilon and
                s['kinematic'] == 'Q' + q2 + '_W' + w]
    require(settings, 'no Sigma settings for requested combination')
    return data, settings


def prepare(root, source, archive, epsilon, q2, w, output=None):
    data, settings = settings_for(epsilon, q2, w)
    payloads = archive_payloads(archive, data)
    provision(root, source, output)
    prefix = settings[0]['settings_member'].rsplit('/', 1)[0] + '/'
    mapping = {**STAGE, **{name: name for name in data['common_tables']}}
    safe_tree(root, output)
    for name, destination in mapping.items():
        raw = payloads[prefix + name]
        if name == 'recon_hcana.C':
            raw = reconstruction_macro(raw, data['common_sources'][name]['archive_sha256'])
        writable(root, destination).write_bytes(raw)
    for setting in settings:
        writable(root, 'input/backgrounds/sigma0/' + setting['canonical_stem'] + '.inp').write_bytes(
            payloads[setting['input_member']])
    for name in ('worksim', 'OUTPUTS', 'recon_hcana', 'logs'):
        (root / name).mkdir(exist_ok=True)
    # Native SIMC prepends input/ to the stdin stem. Ordinary peers already use
    # input as a channel link; private Sigma keeps the canonical input at its root.
    for setting in settings:
        stem = setting['canonical_stem']
        writable(root, 'input/' + stem + '.inp').write_bytes(payloads[setting['input_member']])
    return settings


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('select', 'prepare', 'guard'))
    parser.add_argument('--epsilon')
    parser.add_argument('--q2')
    parser.add_argument('--w')
    parser.add_argument('--base', type=Path)
    parser.add_argument('--source', type=Path)
    parser.add_argument('--archive', type=Path)
    parser.add_argument('--output', type=Path, help='admitted Sigma OUTPUTS target only')
    args = parser.parse_args(argv)
    require(not any(key.startswith('LT_BG_SIGMA0_') and value for key, value in os.environ.items()),
            'Sigma consumer bindings must remain unset during generation')
    if args.mode == 'select':
        _, settings = settings_for(args.epsilon, args.q2, args.w)
    elif args.mode == 'guard':
        safe_tree(args.base.resolve(), args.output)
        return 0
    else:
        require(args.base and args.source and args.archive, 'Sigma site configuration required')
        settings = prepare(args.base.resolve(), args.source.resolve(), args.archive.resolve(),
                           args.epsilon, args.q2, args.w, args.output)
    for setting in settings:
        print(setting['canonical_stem'])
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (AdmissionError, OSError, KeyError, ValueError, subprocess.CalledProcessError,
            zipfile.BadZipFile) as exc:
        print('KSigma0 BLOCKED: ' + str(exc), file=sys.stderr)
        sys.exit(1)
