"""Deterministic admission/runner/adapter tests; no actual SIMC/ROOT execution.

Optional KSIGMA0_TEST_ARCHIVE points to the original external ZIP for all real
member admissions. Synthetic rows/stub executables never establish farm physics.
"""
import copy
import hashlib
import importlib.util
import io
import json
import math
import os
from pathlib import Path
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

REPO = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


p = module('ksigma_prepare', REPO / 'background_samples/prepare_ksigma0.py')
v = module('ksigma_validate', REPO / 'src/setup/validate_ksigma0_output.py')


def executable(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(0o700)


def row(x=0., y=0., weight=1.):
    data = dict.fromkeys(v.IMMUTABLE, 0.)
    data.update(ssxfp=x, ssyfp=y, Weight=weight)
    return data


def hist():
    return """H(e,e'K) producing a SIGMA0
doing_kaon= T doing_pion= F doing_delta= F doing_semi= F doing_phsp= F
doing_hydkaon= T doing_decay= T using_rad= T mc_smear= T
using_Eloss= T correct_Eloss= T which_kaon= 1
Ngen (request) = 200000
Ncontribute = 200000
normfac = 0.463860D+08
Mtar_struc = 938.272 MeV Mrec_struc = 0.119264E+04 MeV
Ebeam = 10590.6631 MeV
"""


class AdmissionTests(unittest.TestCase):
    def test_exact_reviewed_lookup_and_all_25_stems(self):
        data = p.load_manifest()
        self.assertEqual(len({s['canonical_stem'] for s in data['settings']}), 25)
        for s in data['settings']:
            with self.subTest(stem=s['canonical_stem']):
                kin = s['kinematic'].replace('_', '')
                self.assertEqual(s['canonical_stem'], 'Prod_Coin_' + kin + s['setting'] + '_' + s['epsilon'] + 'e')
                self.assertEqual(p.select(data, [s['canonical_stem']]), [s])
                self.assertEqual(s['requested_successes'], 200000)
        for kin in {s['kinematic'] for s in data['settings']}:
            self.assertEqual({(s['setting'], s['epsilon']) for s in data['settings'] if s['kinematic'] == kin},
                             {('left', 'low'), ('center', 'low'), ('left', 'high'),
                              ('center', 'high'), ('right', 'high')})

    def test_unknown_right_low_duplicate_empty_and_hostile_setting(self):
        data = p.load_manifest()
        stem = data['settings'][0]['canonical_stem']
        for stems in ([], [stem, stem], ['Prod_Coin_Q4p4W2p74right_lowe'], ['x;touch nope'], ['other']):
            with self.subTest(stems=stems), self.assertRaises(p.AdmissionError):
                p.select(data, stems)

    def test_pinned_manifest_change_rejected(self):
        with patch.object(p, 'file_hash', return_value='0' * 64), self.assertRaises(p.AdmissionError):
            p.load_manifest()

    def archive(self, directory, hostile=None, alter=False):
        data = {'flags': p.load_manifest()['flags'], 'common_sources': {}, 'common_tables': {},
                'settings': [{'input_member': 's/input.inp', 'settings_member': 's/settings.json',
                              'historical_hist_member': 's/out.hist'}]}
        inp = '\n'.join(k + ' = ' + str(x) for k, x in data['flags'].items()).encode()
        cfg = json.dumps({'program_settings': data['flags'],
                          'recon_hcana_settings': {'mode': 'kaon', 'hadron_mass': 0.493677}}).encode()
        items = {'s/input.inp': inp, 's/settings.json': cfg, 's/out.hist': hist().encode()}
        for key in ('input', 'settings', 'historical_hist'):
            data['settings'][0][key + '_sha256'] = p.digest(items[data['settings'][0][key + '_member']])
        if alter:
            items['s/input.inp'] += b'changed'
        path = directory / 'archive.zip'
        with zipfile.ZipFile(path, 'w') as z:
            for name, b in items.items():
                z.writestr(name, b)
            if hostile:
                info = zipfile.ZipInfo(hostile)
                if hostile == 'link':
                    info.external_attr = (stat.S_IFLNK | 0o777) << 16
                z.writestr(info, b'outside')
        data['sha256'] = p.file_hash(path)
        return path, data

    def test_bounded_archive_positive_and_outer_member_hash_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, data = self.archive(Path(tmp))
            self.assertEqual(len(p.archive_payloads(path, data)), 3)
            data['sha256'] = '0' * 64
            with self.assertRaisesRegex(p.AdmissionError, 'archive SHA256'):
                p.archive_payloads(path, data)
            path, data = self.archive(Path(tmp), alter=True)
            with self.assertRaisesRegex(p.AdmissionError, 'member hash'):
                p.archive_payloads(path, data)

    def test_archive_traversal_absolute_symlink_and_duplicate(self):
        for name in ('../escape', '/absolute', 'a\\b', 'C:/x', 's/input.inp', 'link'):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                import warnings
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', UserWarning)
                    path, data = self.archive(Path(tmp), hostile=name)
                with self.assertRaises(p.AdmissionError):
                    p.archive_payloads(path, data)

    def test_archive_size_bound(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, data = self.archive(Path(tmp))
            with patch.object(p, 'MAX_MEMBER', 8), self.assertRaises(p.AdmissionError):
                p.archive_payloads(path, data)

    def test_wrong_reaction_and_duplicate_input_flag(self):
        data = p.load_manifest()
        raw = '\n'.join(k + ' = ' + str(x) for k, x in data['flags'].items()).encode()
        cfg = json.dumps({'program_settings': data['flags'],
                          'recon_hcana_settings': {'mode': 'kaon', 'hadron_mass': 0.493677}}).encode()
        for bad in (raw.replace(b'which_kaon = 1', b'which_kaon = 0'), raw + b'\nngen = 1'):
            with self.assertRaises(p.AdmissionError):
                p.validate_input(bad, cfg, data)

    def test_real_external_archive_all_members_and_historical_reports(self):
        archive = os.environ.get('KSIGMA0_TEST_ARCHIVE')
        if not archive:
            self.skipTest('original external archive not configured')
        data = p.load_manifest()
        payloads = p.archive_payloads(Path(archive), data)
        self.assertEqual(len(payloads), 900)
        for s in data['settings']:
            prefix = s['settings_member'].rsplit('/', 1)[0] + '/'
            raw = payloads[prefix + 'recon_hcana.C']
            expected = data['common_sources']['recon_hcana.C']['archive_sha256']
            derived = p.reconstruction_macro(raw, expected)
            self.assertNotEqual(derived, raw)
            self.assertEqual(derived.replace(p.FILE_OWNED_DESTRUCTOR, p.ARCHIVED_DESTRUCTOR), raw)
            result = v.parse_hist(payloads[s['historical_hist_member']].decode())
            self.assertEqual(result['normfac'], s['historical_normfac'])


    @unittest.skipUnless(shutil.which('git'), 'Git required for checkout bytes test')
    def test_published_manifest_survives_git_checkout(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            name = p.MANIFEST.relative_to(REPO)
            manifest = root / name
            manifest.parent.mkdir()
            shutil.copyfile(p.MANIFEST, manifest)
            shutil.copyfile(REPO / '.gitattributes', root / '.gitattributes')
            subprocess.run(['git', 'init', '-q', str(root)], check=True)
            git = ['git', '-C', str(root), '-c', 'core.autocrlf=input']
            blob = subprocess.check_output(git + ['hash-object', '-w', str(name)]).strip()
            manifest.write_bytes(subprocess.check_output(git + ['cat-file', 'blob', blob.decode()]))
            self.assertEqual(p.file_hash(manifest), p.MANIFEST_SHA)
            with patch.object(p, 'MANIFEST', manifest):
                self.assertEqual(len(p.load_manifest()['settings']), 25)

    def test_reconstruction_derives_only_the_file_ownership_change(self):
        raw = b'prefix\n' + p.ARCHIVED_DESTRUCTOR + b'suffix\n'
        self.assertEqual(p.reconstruction_macro(raw, p.digest(raw)),
                         b'prefix\n' + p.FILE_OWNED_DESTRUCTOR + b'suffix\n')
        with self.assertRaisesRegex(p.AdmissionError, 'hash'):
            p.reconstruction_macro(raw, '0' * 64)
        duplicate = raw + p.ARCHIVED_DESTRUCTOR
        with self.assertRaisesRegex(p.AdmissionError, 'destructor'):
            p.reconstruction_macro(duplicate, p.digest(duplicate))


class AdapterTests(unittest.TestCase):
    def test_pyroot_loaded_identity_and_validator_drift_fail_before_events(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            core, module_path = root / 'libCore.so', root / '__init__.py'
            core.write_bytes(b'core fixture')
            module_path.write_bytes(b'ROOT fixture')
            class ROOT:
                __file__ = str(module_path)
                class gROOT:
                    @staticmethod
                    def GetVersionInt(): return 62408
            real_open = open
            def opener(name, *args, **kwargs):
                if name == '/proc/self/maps':
                    return io.StringIO('000-111 r-xp 0 00:00 1 ' + str(core) + '\n')
                return real_open(name, *args, **kwargs)
            with patch('builtins.open', side_effect=opener):
                identity = v.root_identity(ROOT)
            self.assertEqual(identity['core'], str(core))
            self.assertEqual(identity['version_int'], 62408)
            with patch.dict(sys.modules, {'ROOT': ROOT}), \
                    patch.object(v, 'root_identity', return_value=identity), \
                    patch.object(v, 'open_tree') as events, self.assertRaisesRegex(ValueError, 'identity changed'):
                v.validate_attempt(root, {'root_runtime': {'pyroot': {'wrong': True}}})
            events.assert_not_called()

    def test_current_sidecar_fields_and_sigma_recoil(self):
        parsed = v.parse_hist(hist())
        self.assertEqual(parsed['Ncontribute'], 200000)
        self.assertEqual(parsed['normfac'], 46386000)
        for old, new in (('SIGMA0', 'LAMBDA'), ('which_kaon= 1', 'which_kaon= 0'),
                         ('200000', '100'), ('normfac = 0.463860D+08', 'normfac = -1'),
                         ('0.119264E+04', '0.111568E+04'), ('doing_decay= T', 'doing_decay= F')):
            with self.subTest(old=old), self.assertRaises(ValueError):
                v.parse_hist(hist().replace(old, new))
        with self.assertRaises(ValueError):
            v.parse_hist(hist() + '\nnormfac = 3')

    def test_tray_boundaries_all_kinematics_and_float_rounding(self):
        for s in p.load_manifest()['settings']:
            stem = s['canonical_stem']
            tight = s['kinematic'] in ('Q4p4_W2p74', 'Q3p0_W3p14', 'Q5p5_W3p02')
            x, y = (45., 30.) if tight else (55., 50.)
            self.assertTrue(v.tray(row(), stem))
            for r in (row(x), row(-x), row(y=y), row(y=-y), row(x + 1)):
                self.assertFalse(v.tray(r, stem))
        self.assertFalse(v.tray(row(45. - 1e-8), 'Prod_Coin_Q4p4W2p74center_highe'))

    def test_surviving_order_signed_weight_and_sumw2(self):
        raw = [row(weight=2.), row(50., weight=90.), row(weight=-3.), row(weight=0.)]
        after = [raw[0], raw[2], raw[3]]
        result = v.check_rows(raw, after, 'Prod_Coin_Q4p4W2p74center_highe')
        self.assertEqual(result['surviving_entries'], 3)
        self.assertEqual(result['sum_Weight'], -1)
        self.assertEqual(result['sumw2_Weight'], 13)
        for bad in (after[::-1], after[:-1], raw, [dict(after[0], Weight=4), *after[1:]],
                    [dict(after[0], hsdelta=1), *after[1:]]):
            with self.assertRaises(ValueError):
                v.check_rows(raw, bad, 'Prod_Coin_Q4p4W2p74center_highe')

    def test_nonfinite_empty_and_zero_weight_rejected(self):
        for raw in ([], [row(weight=math.nan)], [row(weight=0)]):
            with self.assertRaises(ValueError):
                v.check_rows(raw, raw, 'Prod_Coin_Q4p4W2p74center_highe')

    def test_identity_clone_stub_preserves_all_branches_and_order(self):
        class Tree:
            Weight = 0.
            def GetListOfBranches(self):
                return []
            def CloneTree(self, count):
                return self
            def Branch(self, name, buffer, leaf):
                self.buffer = buffer
                self.values = []
                self.args = (name, leaf)
                return True
            def GetEntries(self):
                return 3
            def GetEntry(self, i):
                self.Weight = [2., -3., 0.][i]
                return 1
            def Fill(self):
                self.values.append(self.buffer[0])
                return 1
            def Write(self):
                return 1
        class File:
            def IsZombie(self): return False
            def cd(self): pass
            def Close(self): pass
        class ROOT:
            class TFile:
                @staticmethod
                def Open(*args): return File()
        with tempfile.TemporaryDirectory() as tmp:
            tree = Tree()
            v.clone_identity(ROOT, tree, Path(tmp) / 'candidate.root')
            self.assertEqual(tree.values, [2., -3., 0.])
            self.assertEqual(tree.args, ('iter_weight', 'iter_weight/D'))
            (Path(tmp) / 'candidate.root').touch()
            with self.assertRaises(ValueError):
                v.clone_identity(ROOT, tree, Path(tmp) / 'candidate.root')

    def test_full_root_validator_stub_and_incompatible_branches_or_weight_copy(self):
        class Named:
            def __init__(self, name): self.name = name
            def GetName(self): return self.name
            def GetLenStatic(self): return 1
            def GetLeafCount(self): return None
            def GetTypeName(self): return 'Float_t'
        class Tree:
            def __init__(self, data): self.data = data
            def GetListOfBranches(self): return [Named(n) for n in self.data[0]]
            def GetLeaf(self, name): return Named(name) if name in self.data[0] else None
            def GetEntries(self): return len(self.data)
            def GetEntry(self, i): self.current = self.data[i]; return 1
            def __getattr__(self, name): return self.current[name]
            def InheritsFrom(self, name): return name == 'TTree'
        class File:
            def __init__(self, tree): self.tree = tree
            def IsZombie(self): return False
            def TestBit(self, bit): return False
            def Get(self, name): return self.tree if name == 'h10' else None
            def Close(self): pass
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            stem = 'Prod_Coin_Q4p4W2p74center_highe'
            (root / 'OUTPUTS').mkdir()
            (root / 'OUTPUTS' / (stem + '.hist')).write_text(hist())
            raw = [row(weight=2.), row(x=50.), row(weight=-3.)]
            after = []
            for r in (raw[0], raw[2]):
                r = dict(r, **dict.fromkeys(set(v.REQUIRED) - set(r), 0.))
                r.update(Q2=4.4, W=2.74, t=-0.5, missmass=1.19264, phipq=v.f32(math.pi))
                after.append(r)
            for failure in (None, 'signed-native', 'nonfinite-t', 'nonfinite-mm', 'wrong-detector',
                            'missing-axis', 'wrong-units', 'lossy-copy'):
                (root / 'OUTPUTS' / (stem + '_consumer.root')).unlink(missing_ok=True)
                data = copy.deepcopy(after)
                if failure == 'signed-native':
                    data[0].update(t=0., missmass=0.)
                    data[1].update(t=-101., missmass=-6.)  # extreme with in-window ssdelta
                if failure == 'nonfinite-t': data[0]['t'] = math.inf
                if failure == 'nonfinite-mm': data[0]['missmass'] = math.nan
                if failure == 'wrong-detector': data[0]['phgcer_x_det'] = 99.
                if failure == 'missing-axis':
                    del data[0]['phgcer_x_det']
                if failure == 'wrong-units':
                    data[0]['phipq'] = 180.
                files = {str(root / 'recon_hcana' / (stem + '.root')): Tree(raw),
                         str(root / 'recon_hcana' / (stem + '_recon.root')): Tree(data)}
                class ROOT:
                    class TFile:
                        kRecovered = 1
                        @staticmethod
                        def Open(path, mode): return File(files[path])
                def clone(ROOT, source, target):
                    copied = [dict(r, iter_weight=r['Weight']) for r in source.data]
                    if failure == 'lossy-copy':
                        copied[0]['iter_weight'] = 1.
                    target.write_bytes(b'checked ROOT stub')
                    files[str(target)] = Tree(copied)
                for path in files:
                    Path(path).parent.mkdir(parents=True, exist_ok=True)
                    Path(path).write_bytes(b'input ROOT stub')
                parsed = v.parse_hist(hist())
                parsed['Ncontribute'] = 3  # Explicit tiny ROOT stub; not generator evidence.
                with self.subTest(failure=failure), patch.dict(sys.modules, {'ROOT': ROOT}), \
                        patch.object(v, 'parse_hist', return_value=parsed), \
                        patch.object(v, 'root_identity', return_value={'stub': True}), \
                        patch.object(v, 'downstream_selection', side_effect=ValueError('fixture has no production context')), \
                        patch.object(v, 'clone_identity', side_effect=clone):
                    if failure not in (None, 'signed-native'):
                        with self.assertRaises(ValueError):
                            v.validate_attempt(root, {'stem': stem, 'root_runtime': {'pyroot': {'stub': True}}})
                        self.assertFalse((root / 'OUTPUTS' / (stem + '_consumer.root')).exists())
                    else:
                        result = v.validate_attempt(root, {'stem': stem, 'root_runtime': {'pyroot': {'stub': True}}})
                        self.assertTrue(result['iter_weight_identity'])
                        self.assertFalse(result['scientific_acceptance'])
                        self.assertEqual(result['native_support']['downstream']['status'], 'BLOCKED')
                        self.assertEqual(result['sumw2_Weight'], 13.)
                        if failure == 'signed-native':
                            groups = result['native_support']['groups']
                            self.assertEqual(groups['union']['count'], 2)
                            self.assertEqual(groups['extreme']['count'], 1)
                            self.assertEqual(groups['delta_outside_SHMS']['count'], 0)
                            self.assertEqual(result['support']['missmass'], [-6., 0.])
                        files[str(root / 'OUTPUTS' / (stem + '.root'))] = files[str(root / 'recon_hcana' / (stem + '.root'))]
                        files[str(root / 'OUTPUTS' / (stem + '_recon.root'))] = files[str(root / 'recon_hcana' / (stem + '_recon.root'))]
                        (root / 'OUTPUTS' / (stem + '_consumer.root')).unlink()
                        for suffix in ('.root', '_recon.root'):
                            (root / 'OUTPUTS' / (stem + suffix)).write_bytes(b'input ROOT stub')
                        flat = v.validate_attempt(root, {'stem': stem, 'root_runtime': {'pyroot': {'stub': True}}}, root / 'OUTPUTS')
                        self.assertEqual(flat['sumw2_Weight'], result['sumw2_Weight'])
                        retained = root / 'OUTPUTS' / (stem + '_consumer.root')
                        before = retained.read_bytes()
                        with self.assertRaisesRegex(ValueError, 'already exists'):
                            v.validate_attempt(root, {'stem': stem, 'root_runtime': {'pyroot': {'stub': True}}}, root / 'OUTPUTS')
                        self.assertEqual(retained.read_bytes(), before)
                        if failure is None:
                            # Actual CLI publication path from independent probe.
                            # Admission is isolated here; the identity fixture above
                            # exercises that separate guard with retained evidence.
                            retained.unlink()
                            context={'stem':stem,'root_runtime':{'pyroot':{'stub':True}}}
                            (root/'runtime.json').write_text(json.dumps(context))
                            for suffix in ('.C','.h'):
                                (root/'recon_hcana'/('recon_hcana'+suffix)).write_text('stub macro')
                            receipt=root/'validation.json'
                            original_open,original_link,original_fsync=Path.open,os.link,os.fsync
                            original_cleanup,original_print=tempfile.TemporaryDirectory.cleanup,print
                            for fault in ('create','write','flush','close','fsync','inventory','record-link',
                                          'after-record-link','raced-record','raced-consumer','consumer-cleanup','receipt-cleanup','print'):
                                with self.subTest(publication_fault=fault):
                                    def opener(path,mode='r',*args,**kwargs):
                                        if path.name!='validation.json' or mode!='x':
                                            return original_open(path,mode,*args,**kwargs)
                                        if fault=='create':raise PermissionError('injected receipt create')
                                        handle=original_open(path,mode,*args,**kwargs)
                                        class Record:
                                            def __enter__(self):return self
                                            def write(self,text):
                                                if fault=='write':
                                                    handle.write(text[:5]);raise OSError('injected receipt write')
                                                return handle.write(text)
                                            def flush(self):
                                                if fault=='flush':raise OSError('injected receipt flush')
                                                return handle.flush()
                                            def fileno(self):return handle.fileno()
                                            def __exit__(self,*args):
                                                handle.close()
                                                if fault=='close':raise OSError('injected receipt close')
                                        return Record()
                                    def link(source,target):
                                        target=Path(target)
                                        if fault=='raced-consumer' and target==retained:
                                            target.write_bytes(b'preserve concurrent consumer');raise FileExistsError('injected concurrent consumer')
                                        if target==receipt:
                                            if fault=='record-link':raise OSError('injected receipt link')
                                            if fault=='raced-record':
                                                target.write_text('preserve concurrent receipt');raise FileExistsError('injected concurrent receipt')
                                            if fault=='after-record-link':
                                                original_link(source,target);raise OSError('injected after receipt link')
                                        original_link(source,target)
                                    def sync(fd):
                                        if fault=='fsync':raise OSError('injected receipt fsync')
                                        original_fsync(fd)
                                    def cleanup(directory):
                                        original_cleanup(directory)
                                        if (fault=='consumer-cleanup' and Path(directory.name).name.startswith('.sigma0-validation-')) or (fault=='receipt-cleanup' and Path(directory.name).name.startswith('.sigma-receipt-')):
                                            raise OSError('injected staging cleanup')
                                    def output(*args,**kwargs):
                                        if fault=='print':raise OSError('injected owner output')
                                        return original_print(*args,**kwargs)
                                    def inv(*args):
                                        if fault=='inventory':raise OSError('injected owner inventory')
                                        return {}
                                    with patch.object(v,'attempt_sources',return_value={}), \
                                            patch.object(v,'inventory',side_effect=inv),patch.object(Path,'open',opener), \
                                            patch.object(v.os,'link',side_effect=link),patch.object(v.os,'fsync',side_effect=sync), \
                                            patch.object(tempfile.TemporaryDirectory,'cleanup',cleanup),patch('builtins.print',output), \
                                            patch.object(sys,'argv',['validator','validate',str(root),'--output',str(root/'OUTPUTS')]):
                                        with self.assertRaises(OSError):v.main()
                                    if fault=='raced-record':
                                        self.assertEqual(receipt.read_text(),'preserve concurrent receipt');self.assertFalse(retained.exists())
                                        receipt.unlink()  # fixture-owned conflict, after preservation assertion
                                    elif fault=='raced-consumer':
                                        self.assertEqual(retained.read_bytes(),b'preserve concurrent consumer');self.assertFalse(receipt.exists())
                                        retained.unlink()  # fixture-owned conflict
                                    else:
                                        self.assertFalse(retained.exists());self.assertFalse(receipt.exists())
                                    self.assertFalse(list(root.glob('.sigma-receipt-*')))
                                    self.assertFalse(list((root/'OUTPUTS').glob('.sigma0-validation-*')))
                                    # Same untouched inputs can immediately retry.
                                    with patch.object(v,'attempt_sources',return_value={}), \
                                            patch.object(v,'inventory',return_value={}),patch('builtins.print'), \
                                            patch.object(sys,'argv',['validator','validate',str(root),'--output',str(root/'OUTPUTS')]):
                                        v.main()
                                        completed=(retained.read_bytes(),receipt.read_bytes())
                                        with self.assertRaisesRegex(ValueError,'existing validation record preserved'):v.main()
                                        self.assertEqual((retained.read_bytes(),receipt.read_bytes()),completed)
                                    self.assertEqual(json.loads(receipt.read_text())['products'][retained.name],v.file_hash(retained))
                                    retained.unlink();receipt.unlink()  # successful fixture pair only

    def test_retained_attempt_binding_before_after_hashes_and_aliases(self):
        import runpy
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp).resolve();job=root/'job';analysis=root/'analysis';volatile=root/'volatile'
            out=volatile/'OUTPUT/Analysis/KaonLT/background_samples/sigma0'
            macro=job/'recon_hcana/recon_hcana.C';macro.parent.mkdir(parents=True);out.mkdir(parents=True)
            stem='Prod_Coin_Q4p4W2p74right_highe'
            original=b'prefix\n'+p.ARCHIVED_DESTRUCTOR
            macro.write_bytes(p.reconstruction_macro(original,p.digest(original)))
            header=macro.with_suffix('.h');header.write_bytes(b'reviewed synthetic header')
            for suffix in v.NATIVE_SUFFIXES+('_recon.root',): (out/(stem+suffix)).write_text('retained '+suffix)
            identity={'stub': True};context=dict(stem=stem,root_runtime=dict(pyroot=identity))
            (job/'runtime.json').write_text(json.dumps(context))
            logs=analysis/'log/background_samples/sigma0'/(stem+'.attempt');logs.mkdir(parents=True)
            alias=root/'job-alias';alias.symlink_to(job)
            (logs/'reconstruction.log').write_text('Processing '+str(alias/'recon_hcana/recon_hcana.C')+'("'+stem+'", "kaon", 0.493677)...')
            (logs/'generator.log').write_text('filename= input/'+stem+'.inp\n')
            (logs/'converter.log').write_text('opening file: ../../worksim/'+stem+'.bin\n')
            (logs/'root-probe.log').write_text('KSIGMA0_VALIDATOR='+json.dumps(identity)+'\n')
            data={'common_sources':{'recon_hcana.C':{'archive_sha256':p.digest(original)},
                                    'recon_hcana.h':{'archive_sha256':v.file_hash(header)}}}
            helper=dict(load_manifest=lambda:data,FILE_OWNED_DESTRUCTOR=p.FILE_OWNED_DESTRUCTOR,
                        ARCHIVED_DESTRUCTOR=p.ARCHIVED_DESTRUCTOR,reconstruction_macro=p.reconstruction_macro)
            roles=dict(LTANAPATH=str(analysis),VOLATILEPATH=str(volatile),ANATYPE='Kaon',SIMCPATH=str(root/'production'),
                       BACKGROUND_SIMC_PATH=str(root/'ordinary'),KSIGMA0_BASE=str(root/'dedicated'))
            evidence=logs/'validation.log'
            bound_paths=list(out.iterdir())+[job/'runtime.json',macro,header]+list(logs.glob('*.log'))
            retained_bindings={str(q.resolve()):v.file_hash(q) for q in bound_paths}
            evidence.write_text('KSIGMA0_VALIDATOR='+json.dumps(dict(stem=stem,products=v.inventory(out,stem),
                                retained_attempt_sources_sha256=retained_bindings))+'\n')
            before={str(q):q.read_bytes() for q in root.rglob('*') if q.is_file()}
            with patch.object(runpy,'run_path',return_value=helper), \
                    patch.object(v,'launcher_roles',return_value=roles):
                result=v.attempt_sources(job,out,context)
                self.assertTrue(all(v.file_hash(Path(q))==sha for q,sha in result.items()))
                # Independent probe: same JOB/logs must not bless a second
                # same-stem output directory or changed bytes in the real one.
                other=root/'different-attempt-output';other.mkdir()
                for suffix in v.NATIVE_SUFFIXES+('_recon.root',): (other/(stem+suffix)).write_text('different '+suffix)
                with self.assertRaisesRegex(ValueError,'admitted flat'):v.attempt_sources(job,other,context)
                for q in other.iterdir():q.unlink()
                other.rmdir()
                raw=out/(stem+'.root');old=raw.read_bytes();raw.write_bytes(b'different same-stem run')
                with self.assertRaisesRegex(ValueError,'contemporaneous'):v.attempt_sources(job,out,context)
                raw.write_bytes(old)
                archived=evidence.read_bytes()
                incomplete=json.loads(archived.decode().split('=',1)[1]);incomplete.pop('retained_attempt_sources_sha256')
                evidence.write_text('KSIGMA0_VALIDATOR='+json.dumps(incomplete)+'\n')
                with self.assertRaisesRegex(ValueError,'contemporaneous JOB/product bindings'):v.attempt_sources(job,out,context)
                evidence.unlink()
                with self.assertRaisesRegex(ValueError,'no contemporaneous product-to-JOB'):v.attempt_sources(job,out,context)
                runtime_before=(job/'runtime.json').read_bytes()
                with self.assertRaisesRegex(ValueError,'do not stamp retained'):v.producer_products(job,out)
                self.assertEqual((job/'runtime.json').read_bytes(),runtime_before)
                evidence.write_bytes(archived)
                (logs/'root-probe.log').write_text('KSIGMA0_VALIDATOR={}\n')
                with self.assertRaisesRegex(ValueError,'ROOT identity mismatch'):v.attempt_sources(job,out,context)
                (logs/'root-probe.log').write_bytes(before[str(logs/'root-probe.log')])
                (logs/'reconstruction.status').write_text('22\n')
                with self.assertRaisesRegex(ValueError,'failed retained stage'):v.attempt_sources(job,out,context)
                (logs/'reconstruction.status').unlink()
            self.assertEqual(before,{str(q):q.read_bytes() for q in root.rglob('*') if q.is_file()})
            # A future live producer captures evidence only after successful
            # current stages; no historical sample is stamped by validation.
            with patch.object(v,'launcher_roles',return_value=roles), patch.object(runpy,'run_path',return_value=helper):
                (job/'started').write_text('new attempt');os.utime(job/'started',(1,1))
                for name in ('generator','converter','reconstruction'): (logs/(name+'.status')).write_text('0\n')
                produced=v.producer_products(job,out)
                (logs/'product-identity.log').write_text('KSIGMA0_VALIDATOR='+json.dumps(produced)+'\n')
                (logs/'product-identity.status').write_text('0\n')
                context=json.loads((job/'runtime.json').read_text())
                v.attempt_sources(job,out,context)
                wrong=dict(produced,job=str(root/'another-JOB'))
                wrong_context=dict(context,producer_products=wrong)
                (logs/'product-identity.log').write_text('KSIGMA0_VALIDATOR='+json.dumps(wrong)+'\n')
                with self.assertRaisesRegex(ValueError,'JOB identity mismatch'):v.attempt_sources(job,out,wrong_context)
                (logs/'product-identity.log').write_text('KSIGMA0_VALIDATOR='+json.dumps(produced)+'\n')
                with self.assertRaisesRegex(ValueError,'identity preserved'):v.producer_products(job,out)


class HistoricalAdmissionTests(unittest.TestCase):
    class Tree:
        def __init__(self, data, names=None, kind='Float_t'):
            self.data, self.names, self.kind = data, list(names or v.SIGMA_TAGS), kind
        def GetListOfBranches(self):
            from types import SimpleNamespace
            return [SimpleNamespace(GetName=lambda n=n:n) for n in self.names]
        def GetLeaf(self,name):
            from types import SimpleNamespace
            return SimpleNamespace(GetLenStatic=lambda:1, GetLeafCount=lambda:None, GetTypeName=lambda:self.kind)
        def GetEntries(self): return len(self.data)
        def GetEntry(self,i): self.current=self.data[i];return 1
        def __getattr__(self,n): return self.current[n]

    def binary(self, data, endian='<', width=4, tags=None):
        tags=list(tags or v.SIGMA_TAGS)
        def record(payload):
            size=struct.pack(endian+('i' if width==4 else 'q'),len(payload))
            return size+payload+size
        header=record(struct.pack(endian+'i',len(tags)))
        header+=b''.join(record(n.encode().ljust(16,b' ')) for n in tags)
        return header+b''.join(record(struct.pack(endian+'d',r[n])) for r in data for n in tags)

    def test_complete_native_stream_float_bits_and_both_byte_orders(self):
        records=[dict.fromkeys(v.SIGMA_TAGS,0.),dict.fromkeys(v.SIGMA_TAGS,-0.)]
        records[0].update(Weight=-2.,hsdelta=1.+2**-25)
        converted=[{n:v.f32(x) for n,x in r.items()} for r in records]
        with tempfile.TemporaryDirectory() as tmp:
            binary=Path(tmp)/'original.bin'
            for endian in ('<','>'):
                binary.write_bytes(self.binary(records,endian))
                result=v.binary_raw_identity(binary,self.Tree(converted),2)
                self.assertTrue(result['all_float32_bits_equal'])
                self.assertEqual(result['entries'],2)
                self.assertEqual(result['byte_order'],'little' if endian=='<' else 'big')

    def test_frozen_hist_input_float_metadata_and_setting_mismatch(self):
        metadata='momentum = 4707.2900 5378.2202 MeV/c\nangle = 17.0180 12.8730 deg\nxptar offset = 0.0025 -0.0001 mr\nyptar offset = 0.0017 -0.0006 mr\nangle = 0.000000E+00 deg abundancy = 0.100000E+03 %\n'
        inp='Ebeam = 10590.663\nspec%e%P = 4707.29\nspec%p%P = 5378.22\nspec%e%theta = 17.018\nspec%p%theta = 12.873\n'
        # Farm x offsets; additional nonzero y offsets exercise all four conversions.
        inp+='spec%e%offset%xptar = 2.51\nspec%p%offset%xptar = -0.11\nspec%e%offset%yptar = 1.73\nspec%p%offset%yptar = -0.64\n'
        m=v.historical_metadata(hist()+metadata,inp)
        self.assertEqual(m['kf0'],v.f32(4707.29))
        self.assertEqual(m['e_th'],-v.f32(17.018))
        for key,reported in [('spec_e_xptar_offset',0.0025),('spec_p_xptar_offset',-0.0001),
                             ('spec_e_yptar_offset',0.0017),('spec_p_yptar_offset',-0.0006)]:
            self.assertEqual(m[key],v.f32(reported))  # Returned reconstruction metadata stays as reported.
        for field,value in [('spec%e%offset%xptar','2.51'),('spec%p%offset%xptar','-0.11'),
                            ('spec%e%offset%yptar','1.73'),('spec%p%offset%yptar','-0.64')]:
            broken=inp.replace(field+' = '+value,field+' = 9.0')
            with self.subTest(field=field),self.assertRaisesRegex(ValueError,'setting mismatch: '+field):
                v.historical_metadata(hist()+metadata,broken)
        for broken in (inp.replace('5378.22','5379'),inp.replace('Ebeam','other')):
            with self.assertRaises(ValueError):v.historical_metadata(hist()+metadata,broken)
        with self.assertRaises(ValueError):v.historical_metadata(hist()+metadata+metadata,inp)

    def test_read_only_signed_kinematics_with_numerical_root_api_surrogate(self):
        from types import SimpleNamespace
        class Vector:
            def __init__(self,x=0.,y=0.,z=0.):self.v=(x,y,z)
            def X(self):return self.v[0]
            def Y(self):return self.v[1]
            def Z(self):return self.v[2]
            def Mag(self):return math.sqrt(sum(x*x for x in self.v))
            def Theta(self):return math.atan2(math.hypot(*self.v[:2]),self.Z())
            def Phi(self):return math.atan2(self.Y(),self.X())
            def __sub__(self,b):return Vector(*(x-y for x,y in zip(self.v,b.v)))
            def __mul__(self,k):return Vector(*(x*k for x in self.v))
            def __imul__(self,k):return k*self if isinstance(k,Rotation) else self*k
        class Rotation:
            def SetToIdentity(self):return self
            def RotateAxes(self,x,y,z):self.columns=(x,y,z);return self
            def SetZAxis(self,z,x):
                unit=z*(1/z.Mag());dot=sum(a*b for a,b in zip(x.v,unit.v))
                xx=x-unit*dot;xx=xx*(1/xx.Mag())
                a,b=unit.v,xx.v
                yy=Vector(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
                return self.RotateAxes(xx,yy,unit)
            def Invert(self):self.columns=tuple(Vector(*r) for r in zip(*(c.v for c in self.columns)));return self
            def __mul__(self,v):return Vector(*(sum(c.v[i]*x for c,x in zip(self.columns,v.v)) for i in range(3)))
        class Lorentz:
            def __init__(self,x=0.,y=0.,z=0.,e=0.):self.p,self.e=Vector(x,y,z),e
            def Vect(self):return Vector(*self.p.v)
            def X(self):return self.p.X()
            def Y(self):return self.p.Y()
            def Z(self):return self.p.Z()
            def E(self):return self.e
            def P(self):return self.p.Mag()
            def M2(self):return self.e*self.e-sum(x*x for x in self.p.v)
            def M(self):return math.copysign(math.sqrt(abs(self.M2())),self.M2())
            def SetVectM(self,p,m):self.p=p;self.e=math.sqrt(sum(x*x for x in p.v)+m*m)
            def Angle(self,p):return math.acos(sum(a*b for a,b in zip(self.p.v,p.v))/(self.p.Mag()*p.Mag()))
            def __add__(self,b):return Lorentz(*(x+y for x,y in zip(self.p.v,b.p.v)),self.e+b.e)
            def __sub__(self,b):return Lorentz(*(x-y for x,y in zip(self.p.v,b.p.v)),self.e-b.e)
        ROOT=SimpleNamespace(TVector3=Vector,TRotation=Rotation,TLorentzVector=Lorentz)
        m=dict(Ein=10590.6631,kf0=v.f32(4707.29),Pf0=v.f32(5378.22),e_th=-v.f32(17.018),h_th=v.f32(12.873),
               spec_e_xptar_offset=0.,spec_p_xptar_offset=0.,spec_e_yptar_offset=0.,spec_p_yptar_offset=0.)
        for delta in (0.,-1279.8):
            before=dict.fromkeys(v.SIGMA_TAGS,0.);before['ssdelta']=v.f32(delta)
            result=v.historical_derived(ROOT,before,m)
            # Independent scalar, zero-slope lab-frame calculation, including
            # negative hadron momentum and signed missing invariant mass.
            beam,k,p=m['Ein']/1000,m['kf0']/1000,m['Pf0']/1000*(1+v.f32(before['ssdelta']/100))
            ki=math.sqrt(beam*beam-.00051099**2);ke=math.sqrt(k*k+.00051099**2)
            qx=-k*math.sin(math.radians(m['e_th']));qz=ki-k*math.cos(math.radians(m['e_th']))
            px=p*math.sin(math.radians(m['h_th']));pz=p*math.cos(math.radians(m['h_th']))
            qe=beam-ke;xe=math.sqrt(p*p+.493677**2)
            mm2=v.f32(v.f32(qe)+.938272-xe)**2-(qx-px)**2-(qz-pz)**2
            self.assertAlmostEqual(result['Q2'],v.f32(qx*qx+qz*qz-qe*qe),places=5)
            self.assertAlmostEqual(result['t'],v.f32((qe-xe)**2-(qx-px)**2-(qz-pz)**2),places=4)
            self.assertAlmostEqual(result['missmass'],v.f32(math.copysign(math.sqrt(abs(mm2)),mm2)),places=5)
            self.assertTrue(all(math.isfinite(x) for x in result.values()))
            if delta<0:self.assertLess(result['missmass'],0)

    def test_derived_content_checked_before_any_clone_and_rejects_changed_branch(self):
        import runpy
        from types import SimpleNamespace
        with tempfile.TemporaryDirectory() as tmp:
            job,out,context,logs,helper,roles=self.fixture(tmp);stem=context['stem']
            raw=[dict.fromkeys(v.SIGMA_TAGS,0.),dict.fromkeys(v.SIGMA_TAGS,0.)]
            raw[0]['Weight']=2.;raw[1]['Weight']=-3.
            (job/'worksim'/(stem+'.bin')).write_bytes(self.binary(raw))
            (out/(stem+'.hist')).write_text(hist()+'Ntried = 5\n')
            (logs/'generator.log').write_text('filename= input/'+stem+'.inp\n---> Last Event 5 ... 2 successes\n')
            section='Distributions of Contributing E arm Events:\ndelta CONTRIB y CONTRIB x CONTRIB\n 0 2 0 2 0 2\n'
            section+='Original E arm Events:\ndelta ORIGIN y ORIGIN x ORIGIN\n 0 2 0 4 0 4\n'
            section+='Distributions of Contributing P arm Events:\ndelta CONTRIB y CONTRIB x CONTRIB\n 0 2 0 2 0 2\n'
            (out/(stem+'.gen')).write_text(section)
            (out/(stem+'.geni')).write_text('HMS Trials: 4\nSHMS Trials: 5\n')
            (logs/'reconstruction.log').write_text((logs/'reconstruction.log').read_text()+'\nNgen: 2\nnormfac: 4.6386e+07\nEin: 10590.7\n')
            metadata=dict(Ein=10590.6631)
            parsed=v.parse_hist(hist());parsed.update(Ncontribute=2,Ngen_requested=2)
            # Small native tree fixture; geometry/production tests own scientific
            # formulas separately. This exercises every derived-branch comparison.
            derived=dict(q=2.,Q2=4.4,W=2.74,epsilon=.7,nu=1.,Em=v.f32(-.2),Pm=.4,
                         thetapq=.1,phipq=-.3,t=0.,missmass=-6.,s=7.,u=-1.)
            derived={n:v.f32(x) for n,x in derived.items()}
            after=[dict(r,**derived) for r in raw]
            closed=[]
            def opened(ROOT,path):
                return SimpleNamespace(Close=lambda:closed.append(str(path))),self.Tree(raw if path.name==stem+'.root' else after,
                                                                                       names=list(raw[0]) if path.name==stem+'.root' else list(after[0]))
            with patch.dict(sys.modules,{'ROOT':SimpleNamespace()}),patch.object(v,'root_identity',return_value=context['root_runtime']['pyroot']), \
                    patch.object(v,'launcher_roles',return_value=roles),patch.object(v,'parse_hist',return_value=parsed), \
                    patch.object(v,'historical_metadata',return_value=metadata),patch.object(v,'historical_derived',return_value=derived), \
                    patch.object(v,'open_tree',side_effect=opened):
                before={str(q):q.read_bytes() for q in Path(tmp).rglob('*') if q.is_file()}
                result=v.historical_content(job,out,context)
                self.assertTrue(result['reconstructed']['all_float32_bits_equal'])
                for name in derived:
                    old=after[0][name];after[0][name]=old+1
                    with self.subTest(branch=name),self.assertRaisesRegex(ValueError,'derived mismatch at raw event 0 branch '+name):
                        v.historical_content(job,out,context)
                    after[0][name]=old
                (out/(stem+'.gen')).write_text(section.replace('0 2 0 4','0 3 0 4'))
                with self.assertRaisesRegex(ValueError,'overlapping distribution mismatch'):v.historical_content(job,out,context)
                (out/(stem+'.gen')).write_text(section)
                self.assertEqual(before,{str(q):q.read_bytes() for q in Path(tmp).rglob('*') if q.is_file()})
                self.assertEqual(len(closed),2*(1+len(derived)))

    def test_native_framing_schema_types_values_order_counts_and_EOF_fail_closed(self):
        data=[dict.fromkeys(v.SIGMA_TAGS,0.),dict.fromkeys(v.SIGMA_TAGS,1.)]
        raw=self.binary(data);header=12+len(v.SIGMA_TAGS)*24
        bad_tags=bytearray(raw);bad_tags[16:32]=b'hsdelta extra   '
        duplicate=bytearray(raw);duplicate[40:56]=b'hsdelta'.ljust(16,b' ')
        nonfinite=bytearray(raw);nonfinite[header+4:header+12]=struct.pack('<d',math.nan)
        wrongendian=bytearray(raw);wrongendian[header:header+4]=struct.pack('>i',8)
        broken=bytearray(raw);broken[header+12:header+16]=struct.pack('<i',7)
        cases=[('partial marker',raw[:-1]),('partial event',raw[:-16]),('trailing byte',raw+b'x'),
               ('extra event',raw+raw[header:header+16*len(v.SIGMA_TAGS)]),
               ('record trailer',broken),('mixed endian',wrongendian),('invalid tag',bad_tags),
               ('duplicate tag',duplicate),('nonfinite',nonfinite),('wide marker',self.binary(data,width=8))]
        with tempfile.TemporaryDirectory() as tmp:
            binary=Path(tmp)/'original.bin'
            for label,payload in cases:
                with self.subTest(label=label),self.assertRaises(ValueError):
                    binary.write_bytes(payload);v.binary_raw_identity(binary,self.Tree(data),2)
            binary.write_bytes(raw)
            tests=[(self.Tree(data,kind='Double_t'),2),(self.Tree(data,names=list(v.SIGMA_TAGS)[::-1]),2),
                   (self.Tree(data[::-1]),2),(self.Tree(data),3),(self.Tree(data[:1]),1)]
            changed=copy.deepcopy(data);changed[0]['Weight']=-0.
            tests.append((self.Tree(changed),2))  # +0 and -0 differ in stored bits
            for tree,count in tests:
                with self.subTest(kind=tree.kind,count=count),self.assertRaises(ValueError):
                    v.binary_raw_identity(binary,tree,count)
            changed=copy.deepcopy(data);changed[1]['Weight']=2.
            with self.assertRaisesRegex(ValueError,'event 1 field 45 .*Weight'):
                v.binary_raw_identity(binary,self.Tree(changed),2)

    def fixture(self, directory):
        root=Path(directory).resolve();base=root/'sigma';job=base/'sigma0-job.dHFdP0'
        out=root/'volatile/OUTPUT/Analysis/KaonLT/background_samples/sigma0'
        macro=job/'recon_hcana/recon_hcana.C';macro.parent.mkdir(parents=True);out.mkdir(parents=True)
        stem=v.HISTORICAL_JOBS[job.name]
        original=b'prefix\n'+p.ARCHIVED_DESTRUCTOR
        macro.write_bytes(p.reconstruction_macro(original,p.digest(original)))
        header=macro.with_suffix('.h');header.write_bytes(b'reviewed fixture header')
        for suffix in v.NATIVE_SUFFIXES+('_recon.root',): (out/(stem+suffix)).write_text('retained '+suffix)
        (job/'worksim').mkdir();(job/'worksim'/(stem+'.bin')).write_bytes(b'original fixture binary')
        (base/'input').mkdir();inp=base/'input'/(stem+'.inp');inp.write_text('original fixture input')
        (base/'.kaonlt-sigma0.json').write_text(json.dumps(dict(commit=p.REFERENCE_COMMIT)))
        identity=dict(version_int=62408,module=str(root/'ROOT/__init__.py'),core=str(root/'ROOT/libCore.so'))
        context=dict(stem=stem,root_runtime=dict(pyroot=identity));(job/'runtime.json').write_text(json.dumps(context))
        (job/'started').touch()
        logs=root/'analysis/log/background_samples/sigma0'/(stem+'.original');logs.mkdir(parents=True)
        contents={'reconstruction':'Processing '+str(macro)+'("'+stem+'", "kaon", 0.493677)...',
                  'generator':'filename= input/'+stem+'.inp\n', 'converter':'opening file: ../../worksim/'+stem+'.bin\n',
                  'root-probe':'KSIGMA0_VALIDATOR='+json.dumps(identity)+'\n','root-config':str(root/'ROOT')+'\n',
                  'converter-loader':'libCore.so => '+identity['core']+' (0x1234)\n',
                  'generator-build':'gfortran -O -fdefault-real-8 -c NtupleInit.f\n',
                  'converter-build':'gfortran -O3 -fno-automatic -c make_root_tree.f\n'}
        for n,t in contents.items():(logs/(n+'.log')).write_text(t)
        manifest=dict(common_sources={'recon_hcana.C':dict(archive_sha256=p.digest(original)),
                                     'recon_hcana.h':dict(archive_sha256=v.file_hash(header))},
                      settings=[dict(canonical_stem=stem,input_sha256=v.file_hash(inp))])
        helper=dict(load_manifest=lambda:manifest,FILE_OWNED_DESTRUCTOR=p.FILE_OWNED_DESTRUCTOR,
                    ARCHIVED_DESTRUCTOR=p.ARCHIVED_DESTRUCTOR,reconstruction_macro=p.reconstruction_macro,REFERENCE_COMMIT=p.REFERENCE_COMMIT)
        roles=dict(LTANAPATH=str(root/'analysis'),VOLATILEPATH=str(root/'volatile'),ANATYPE='Kaon',
                   SIMCPATH=str(root/'production'),BACKGROUND_SIMC_PATH=str(root/'ordinary'),KSIGMA0_BASE=str(base))
        return job,out,context,logs,helper,roles

    def test_historical_generator_build_filename_matches_retained_runner(self):
        import runpy
        with tempfile.TemporaryDirectory() as tmp:
            job,out,context,logs,helper,roles=self.fixture(tmp)
            retained=logs/'generator-build.log';wrong=logs/'build.log'
            # Use the actual historical filename independently of the fixture.
            if wrong.exists(): wrong.rename(retained)
            self.assertTrue(retained.is_file());self.assertFalse(wrong.exists())
            before={str(q):q.read_bytes() for q in Path(tmp).rglob('*') if q.is_file()}
            with patch.object(runpy,'run_path',return_value=helper),patch.object(v,'launcher_roles',return_value=roles):
                hashes,_=v.historical_sources(job,out,context,[])
                self.assertIn(str(retained.resolve()),hashes)
                self.assertNotIn(str(wrong.resolve()),hashes)
                self.assertEqual(before,{str(q):q.read_bytes() for q in Path(tmp).rglob('*') if q.is_file()})
                # A same-content build.log must not replace the required log.
                retained.rename(wrong)
                with self.assertRaisesRegex(ValueError,'invalid historical source file'):
                    v.historical_sources(job,out,context,[])
                self.assertFalse((job/'validation.json').exists())
                self.assertFalse(list(out.glob('*consumer*')))

    def test_historical_scope_custody_and_strict_evidence_isolation(self):
        import runpy
        with tempfile.TemporaryDirectory() as tmp:
            job,out,context,logs,helper,roles=self.fixture(tmp)
            with patch.object(runpy,'run_path',return_value=helper),patch.object(v,'launcher_roles',return_value=roles):
                before={str(q):q.read_bytes() for q in Path(tmp).rglob('*') if q.is_file()}
                hashes,evidence=v.historical_sources(job,out,context,[])
                self.assertEqual(evidence['normalized_admission'],'BLOCKED')
                sidecar=out/(context['stem']+'.hist')
                partial=[Path(n) for n in hashes if n!=str(sidecar)]
                _,evidence=v.historical_sources(job,out,context,partial)
                self.assertEqual(evidence['missing_custody_paths'],[str(sidecar)])
                _,evidence=v.historical_sources(job,out,context,[Path(n) for n in hashes])
                self.assertFalse(evidence['missing_custody_paths'])
                alias=Path(tmp)/'alias';alias.symlink_to(job)
                self.assertEqual(v.historical_sources(alias,out,context,[])[0],hashes);alias.unlink()
                for bad in (dict(context,stem=v.HISTORICAL_JOBS['sigma0-job.NF1Jr3']),dict(context,producer_products={})):
                    with self.assertRaises(ValueError):v.historical_sources(job,out,bad,[])
                for name,text in [('product-identity.log','malformed'),('product-identity.status','7'),
                                  ('validation.log','broken receipt'),('validation.log',''),('validation.status','1')]:
                    path=logs/name;path.write_text(text)
                    with self.assertRaisesRegex(ValueError,'strict evidence present'):v.historical_sources(job,out,context,[])
                    path.unlink()
                for name in ('product-identity.log','product-identity.status','validation.log','validation.status'):
                    path=logs/name;path.symlink_to(logs/'absent-evidence')
                    with self.assertRaisesRegex(ValueError,'strict evidence present'):v.historical_sources(job,out,context,[])
                    path.unlink()
                with self.assertRaisesRegex(ValueError,'admitted flat'):v.historical_sources(job,Path(tmp),context,[])
                with self.assertRaisesRegex(ValueError,'outside this original'):v.historical_sources(job,out,context,[Path(__file__)])
                unauthorized=job.with_name('sigma0-job.other');job.rename(unauthorized)
                with self.assertRaisesRegex(ValueError,'unauthorized historical JOB/stem'):v.historical_sources(unauthorized,out,context,[])
                unauthorized.rename(job)
                with patch.object(v,'launcher_roles',return_value=dict(roles,KSIGMA0_BASE=str(Path(tmp)/'elsewhere'))), \
                        self.assertRaises((ValueError,FileNotFoundError)):v.historical_sources(job,out,context,[])
                build=logs/'converter-build.log';saved=build.read_bytes();build.write_text('gfortran -frecord-marker=8 -c make_root_tree.f')
                with self.assertRaisesRegex(ValueError,'Fortran build ABI'):v.historical_sources(job,out,context,[])
                build.write_bytes(saved)
                with self.assertRaisesRegex(ValueError,'no contemporaneous'):v.attempt_sources(job,out,context)
                self.assertEqual(before,{str(q):q.read_bytes() for q in Path(tmp).rglob('*') if q.is_file()})

    def test_historical_cli_detached_custody_change_detection_and_publication(self):
        import runpy
        with tempfile.TemporaryDirectory() as tmp:
            job,out,context,logs,helper,roles=self.fixture(tmp);stem=context['stem']
            entry=[str(REPO/'src/setup/validate_ksigma0_output.py'),'validate',str(job),'--output',str(out)]
            with patch.object(runpy,'run_path',return_value=helper),patch.object(v,'launcher_roles',return_value=roles), \
                    patch.object(v,'historical_content',return_value={'fixture_event_equality':True}) as content:
                # Default must call strict admission, without attempting history.
                with patch.object(sys,'argv',entry),self.assertRaisesRegex(ValueError,'no contemporaneous'):v.main()
                content.assert_not_called()
                with patch.object(sys,'argv',entry+['--historical-retained']),patch('sys.stdout',new_callable=io.StringIO) as stdout, \
                        patch.object(v,'validate_attempt') as validate,self.assertRaisesRegex(ValueError,'custody unresolved'):
                    v.main()
                validate.assert_not_called();self.assertIn('detached_event_integrity',stdout.getvalue())
                self.assertFalse((job/'validation.json').exists());self.assertFalse(list(out.glob('*consumer*')))
                hashes,_=v.historical_sources(job,out,context,[])
                command=entry+['--historical-retained']
                for name in hashes:command+=['--confirm-original',name]
                def attempt(root,context,output,analysis,before_publish,publish):
                    before_publish()
                    staged=Path(tmp)/'checked.tmp';staged.write_bytes(b'checked fixture clone')
                    result={'fixture':True,'scientific_acceptance':False};publish(staged,out/(stem+'_consumer.root'),result)
                    return result
                original=job/'worksim'/(stem+'.bin');old=original.read_bytes()
                def changed(*a):original.write_bytes(b'changed during parity');return {}
                with patch.object(sys,'argv',command),patch.object(v,'historical_content',side_effect=changed), \
                        self.assertRaisesRegex(ValueError,'retained source changed'):v.main()
                self.assertFalse((job/'validation.json').exists());original.write_bytes(old)
                with patch.object(sys,'argv',command),patch.object(v,'validate_attempt',side_effect=attempt),patch('sys.stdout',new_callable=io.StringIO):v.main()
                receipt=json.loads((job/'validation.json').read_text())
                self.assertEqual(receipt['admission_evidence']['basis'],'bounded_historical_three_high')
                self.assertEqual(receipt['admission_evidence']['historical_product_checksums'],'not captured; unknown')
                self.assertEqual(original.read_bytes(),old)
                with patch.object(sys,'argv',command),self.assertRaisesRegex(ValueError,'existing validation record preserved'):v.main()


class PublicationInterruptionTests(unittest.TestCase):
    @unittest.skipUnless(os.name == 'posix', 'actual SIGTERM subprocess regression requires POSIX')
    def test_sigterm_publication_rollback_and_retry(self):
        # Supplied probe: actual publisher, SIGTERM immediately after final link.
        # Corrected expectations: nonzero termination, no orphan, safe retry.
        import signal
        child = r"""
import importlib.util, os, pathlib, signal, sys
path, directory, boundary = sys.argv[1:]
spec=importlib.util.spec_from_file_location('sigma_validator',path)
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
work=pathlib.Path(directory);link=os.link
previous=signal.getsignal(signal.SIGTERM)
def interrupt(source,destination):
    link(source,destination)
    if pathlib.Path(destination).name==boundary:os.kill(os.getpid(),signal.SIGTERM)
v.os.link=interrupt
try:
    v.publish_validation(work,work/'clone.tmp',work/'sample_consumer.root',{'test':True})
except SystemExit as error:
    assert signal.getsignal(signal.SIGTERM)==previous
    raise
raise AssertionError('SIGTERM did not stop publication')
"""
        for boundary in ('sample_consumer.root','validation.json'):
            with self.subTest(boundary=boundary), tempfile.TemporaryDirectory() as tmp:
                work=Path(tmp);source=work/'clone.tmp';source.write_bytes(b'checked synthetic clone')
                historical=work/'historical.root';historical.write_bytes(b'preserve original')
                result=subprocess.run([sys.executable,'-B','-c',child,str(REPO/'src/setup/validate_ksigma0_output.py'),tmp,boundary],
                                      capture_output=True,text=True)
                self.assertEqual(result.returncode,128+signal.SIGTERM,result.stderr)
                self.assertFalse((work/'sample_consumer.root').exists())
                self.assertFalse((work/'validation.json').exists())
                self.assertFalse(list(work.glob('.sigma-receipt-*')))
                self.assertEqual(historical.read_bytes(),b'preserve original')
                self.assertEqual(source.read_bytes(),b'checked synthetic clone')
                previous=signal.getsignal(signal.SIGTERM)
                def prior(signum,frame): pass
                signal.signal(signal.SIGTERM,prior)
                try:
                    v.publish_validation(work,source,work/'sample_consumer.root',{'test':True})
                    self.assertIs(signal.getsignal(signal.SIGTERM),prior)
                    self.assertEqual(json.loads((work/'validation.json').read_text()),{'test':True})
                    completed=((work/'sample_consumer.root').read_bytes(),(work/'validation.json').read_bytes())
                    with self.assertRaisesRegex(ValueError,'existing consumer preserved'):
                        v.publish_validation(work,source,work/'sample_consumer.root',{'test':True})
                    self.assertEqual(completed,((work/'sample_consumer.root').read_bytes(),(work/'validation.json').read_bytes()))
                    self.assertIs(signal.getsignal(signal.SIGTERM),prior)
                finally: signal.signal(signal.SIGTERM,previous)


class CompletionTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which('g++'), 'C++ surrogate requires g++; not an actual ROOT test')
    def test_actual_entry_macro_with_root_api_surrogate(self):
        # Compile the actual entry source. ROOT APIs are explicit stand-ins.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            header = r"""
#include <string>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <csignal>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
using Int_t = int;
class TString { std::string s; public:
 TString(const char *x):s(x){} bool Contains(const char *x) const {return s.find(x)!=std::string::npos;}
 const char *Data() const {return s.c_str();} operator const char *() const {return Data();}
 static TString Format(const char *fmt,...) {char b[4096];va_list a;va_start(a,fmt);vsnprintf(b,sizeof b,fmt,a);va_end(a);return TString(b);}
};
namespace TInterpreter {enum {kNoError=0};}
std::string mode;
struct TObject {virtual ~TObject(){};};
struct TTree:TObject {int GetEntries(){return mode=="empty"?0:3;} int GetEntry(int){return mode=="unreadable"?0:1;}};
struct TFile {enum {kRecovered=1};TTree t;
 static TFile *Open(const char*,const char*){return mode=="missing-handle"?nullptr:new TFile;}
 bool IsOpen(){return mode!="closed";} bool IsZombie(){return mode=="corrupt";}
 bool TestBit(int){return mode=="recovered";}
 TObject *Get(const char*){return mode=="wrong-tree"?nullptr:&t;}
};
struct TROOT {int calls=0;long ProcessLine(const char*,Int_t *error){
 ++calls;*error=0;
 if(mode=="load-error" && calls==1){*error=1;return 0;}
 if(calls==1)return mode=="load-return-error"?-1:0;
 if(mode=="interpreter-zero"){*error=1;return 0;}
 if(mode=="exception")throw std::runtime_error("fixture reconstruction failure");
 if(mode=="signal")raise(SIGTERM);
 if(mode!="missing"){
  std::ofstream("setting_recon.root")<<"ROOT surrogate";
  if(mode=="stale"){timespec ts[2]={{1,0},{1,0}};utimensat(AT_FDCWD,"setting_recon.root",ts,0);}
 }
 return 0x12345; // reproduces the historical object-valued expression
}};
TROOT runtime;TROOT *gROOT=&runtime;
"""
            (root / 'Fake.h').write_text('#pragma once\n' + header)
            for name in ('TFile.h','TInterpreter.h','TROOT.h','TString.h','TTree.h'):
                (root / name).write_text('#include "Fake.h"\n')
            main = root / 'main.cc'
            main.write_text('#include "' + str(REPO / 'src/setup/sigma0_reconstruct.C') +
                            '"\nint main(int argc,char **argv){mode=argv[1];return sigma0_reconstruct("reviewed.C","setting","started");}\n')
            binary = root / 'probe'
            subprocess.run(['g++','-std=c++11','-I',str(root),str(main),'-o',str(binary)], check=True, capture_output=True)
            (root / 'started').write_text('attempt marker')
            os.utime(root / 'started', (1,1))
            expected = {'success':0,'load-error':21,'load-return-error':21,'interpreter-zero':22,'exception':26,'signal':-15,
                        'missing':23,'stale':23,'missing-handle':24,'closed':24,'corrupt':24,
                        'recovered':24,'wrong-tree':25,'empty':25,'unreadable':25}
            for mode, code in expected.items():
                with self.subTest(mode=mode):
                    (root / 'setting_recon.root').unlink(missing_ok=True)
                    result = subprocess.run([binary,mode],cwd=root,capture_output=True)
                    self.assertEqual(result.returncode,code,result.stderr)


class NativeSupportTests(unittest.TestCase):
    def test_signed_joint_weights_and_actual_production_selection(self):
        import bisect
        import types
        # apply_cuts is scalar Python. Its numpy import is unused in these
        # predicates; on minimal WSL only searchsorted gets a bisect surrogate.
        try: import numpy as np
        except ImportError: np = types.SimpleNamespace(searchsorted=lambda e,x,side: bisect.bisect_right(e,x))
        class Polygon:
            def __init__(self, name, n): self.points = [None]*n
            def SetVarX(self,*a): pass
            def SetVarY(self,*a): pass
            def SetPoint(self,i,x,y): self.points[i]=(x,y)
            def IsInside(self,x,y):
                inside=False
                for (x1,y1),(x2,y2) in zip(self.points,self.points[1:]+self.points[:1]):
                    if (y1>y)!=(y2>y) and x < (x2-x1)*(y-y1)/(y2-y1)+x1: inside=not inside
                return inside
        class Axis:
            def __init__(self,n,lo,hi): self.n,self.lo,self.hi=n,lo,hi
            def FindFixBin(self,x):
                return 0 if x<self.lo else self.n+1 if x>=self.hi else 1+int(self.n*(x-self.lo)/(self.hi-self.lo))
        fake_root = types.SimpleNamespace(TCutG=Polygon,TAxis=Axis)
        stem='Prod_Coin_Q4p4W2p74right_highe'
        inp=dict(Q2='4p4',W='2p74',EPSSET='high',POL='1',ParticleType='kaon',tmin=.4,tmax=.9,
                 mm_min=.7,mm_max=1.3,cut_mode='poly',poly_points=[[4,2.5],[5,2.5],[5,3],[4,3]])
        with tempfile.TemporaryDirectory() as tmp, patch.dict(sys.modules,{'ROOT':fake_root,'numpy':np}):
            analysis=Path(tmp)/'existing-analysis.json'
            analysis.write_text(json.dumps(dict(inpDict=inp,histlist=[dict(phi_setting='Right',t_bins=[.4,.6,.9],phi_bins=[-180,0,180])])) )
            selection=v.downstream_selection(stem,analysis)
            def event(weight=1., **changes):
                return dict(Q2=4.4,W=2.74,t=-.8,missmass=1.19264,ssdelta=4.323230,hsdelta=0.,
                            hsxptar=0.,hsyptar=0.,ssxptar=0.,ssyptar=0.,phgcer_x_det=25.,phgcer_y_det=0.,
                            phipq=0.,Weight=weight,**changes)
            base=event()
            def changed(weight=1.,**changes): return dict(base,Weight=weight,**changes)
            records=[changed(2),changed(-3,missmass=-6),changed(5,t=0),changed(-7,t=-101),
                     changed(11,ssdelta=-1279.8),changed(-13,t=0,missmass=0),changed(0,missmass=0),
                     changed(17,missmass=1.4),changed(19,phgcer_x_det=0.,phgcer_y_det=0.),changed(23,phipq=math.pi)]
            result=v.native_support(records,selection);groups=result['groups'];down=result['downstream']
            self.assertEqual(groups['union']['count'],4)
            self.assertEqual(groups['intersection']['count'],1)
            self.assertEqual(groups['tmm_t_only']['count'],1)
            self.assertEqual(groups['tmm_mm_only']['count'],2)
            self.assertEqual(groups['extreme']['count'],2)
            self.assertEqual(groups['delta_outside_SHMS']['count'],1)
            self.assertEqual(groups['total']['sum_Weight'],54)
            self.assertEqual(groups['total']['sumw2_Weight'],1556)
            self.assertTrue(result['disjoint_closure'])
            # MM-only finite anomaly survives broad cuts at in-range delta,
            # contributes signed underflow, and is absent from the MM-window.
            self.assertEqual(down['groups']['extreme']['broad']['retained']['count'],1)
            self.assertEqual(down['groups']['extreme']['broad']['underflow']['sum_Weight'],-3)
            self.assertEqual(down['groups']['extreme']['mm_window']['retained']['count'],0)
            self.assertEqual(down['groups']['total']['broad']['in_range']['sum_Weight'],25)
            self.assertEqual(down['groups']['total']['broad']['overflow']['sum_Weight'],17)
            self.assertEqual(down['broad_spectra']['extreme']['t_bin2/phi_bin2']['0']['normalized_contribution'],-1.5)
            self.assertEqual(down['normal_bin_signed_denominators']['setting'],25)
            self.assertEqual(down['groups']['total']['mm_window']['retained']['count'],2)
            outside=down['broad_spectra']['total']['t_bin2/outside_phi']
            self.assertEqual(sum(v['sum_Weight'] for v in outside.values()),23)
            self.assertTrue(all(v['normalized_contribution'] is None for v in outside.values()))
            self.assertTrue(down['bin_closure'])
            for axis in ('t','missmass','ssdelta'):
                with self.assertRaisesRegex(ValueError,'nonfinite'):
                    v.native_support([dict(base,**{axis:math.nan})],selection)
            saved=Path(tmp)/'json';saved.mkdir()
            ordinary=saved/'kaon_existing_Q4p4W2p74_highe.json';ordinary.write_bytes(analysis.read_bytes())
            fields=['unused']*18;fields[6]=tmp
            with patch.object(v.subprocess,'check_output',return_value=','.join(fields)):
                automatic=v.downstream_selection(stem)
                self.assertEqual(automatic['context']['analysis_json'],str(ordinary.resolve()))
                duplicate=saved/'kaon_other_Q4p4W2p74_highe.json';duplicate.write_bytes(ordinary.read_bytes())
                with self.assertRaisesRegex(ValueError,'ambiguous'):v.downstream_selection(stem)
            for bad in (dict(inp,EPSSET='low'),dict(inp,ParticleType='pion')):
                analysis.write_text(json.dumps(dict(inpDict=bad,histlist=[])))
                with self.assertRaisesRegex(ValueError,'setting mismatch'):v.downstream_selection(stem,analysis)


class ShellTests(unittest.TestCase):
    def fixture(self, tmp):
        root = Path(tmp) / 'repo'
        for name in ('background_samples/set_BackgroundInput.sh', 'src/setup/run_simc_tree',
                     'background_samples/background_samples.conf', 'src/setup/sigma0_reconstruct.C'):
            dst = root / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes((REPO / name).read_bytes())
            dst.chmod(0o700)
        executable(root / 'farm_env/print_ltsep_path_fields.py',
                   'import os\nprint(os.environ["STUB_PATH_FIELDS"])\n')
        executable(root / 'background_samples/prepare_ksigma0.py',
                   'import sys\nprint("SIGMA-DISPATCH",sys.argv[1:])\n')
        return root

    def test_legacy_neutron_delta_sidis_routing_and_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self.fixture(tmp)
            simc = Path(tmp) / 'simc'
            volatile = Path(tmp) / 'volatile'
            (volatile / 'worksim').mkdir(parents=True)
            simc.mkdir()
            (simc / 'recon_hcana').mkdir()
            executable(simc / 'simc', '#!/bin/bash\nread -r stem\nprintf bin > "worksim/$stem.bin"\n')
            executable(simc / 'util/root_tree/make_root_tree',
                       '#!/bin/bash\nread -r stem\nprintf root > "../../worksim/$stem.root"\n')
            tools = Path(tmp) / 'tools'
            executable(tools / 'make', '#!/bin/bash\nexit 0\n')
            executable(tools / 'root', '#!/bin/bash\nprintf "%s\\n" "$@" >> "$ROOT_CALLS"\n')
            fields = ['unused'] * 18
            for i, val in {0: volatile, 13: 'Kaon', 14: 'stubuser', 16: simc, 17: root}.items():
                fields[i] = str(val)
            env = {**os.environ, 'STUB_PATH_FIELDS': ','.join(fields),
                   'PATH': str(tools) + ':' + os.environ['PATH'], 'ROOT_CALLS': str(Path(tmp) / 'calls')}
            conf = root / 'background_samples/background_samples.conf'
            conf.write_text('BACKGROUND_SIMC_PATH="' + str(simc) + '"\nRUN_NEUTRON=true\n'
                            'RUN_DELTA=true\nRUN_SIDIS=true\nBACKGROUND_REACTION="production"\n')
            for channel in ('neutron', 'delta', 'sidis'):
                for arm in ('left', 'center', 'right'):
                    inp = root / 'input/backgrounds' / channel / ('Prod_Coin_Q4p4W2p74' + arm + '_highe.inp')
                    inp.parent.mkdir(parents=True, exist_ok=True)
                    inp.write_text(channel + arm)
            result = subprocess.run(['bash', root / 'background_samples/set_BackgroundInput.sh',
                                     'high', '4p4', '2p74'], env=env, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for channel in ('neutron', 'delta', 'sidis'):
                out = volatile / 'OUTPUT/Analysis/KaonLT/background_samples' / channel
                self.assertEqual(len(list(out.glob('*.root'))), 3)
            self.assertEqual((simc / 'input').readlink(), root / 'input/backgrounds/sidis')
            calls = (Path(tmp) / 'calls').read_text()
            self.assertEqual(calls.count('"production"'), 9)
            self.assertNotIn('0.493677', calls)


@unittest.skipUnless(os.name == 'posix', 'Linux launcher and native path fixtures')
class OrdinarySigmaTests(unittest.TestCase):
    """Actual launcher/runner with deterministic native-tool stand-ins."""

    def fixture(self, tmp, epsilon='high', mixed=False):
        root = ShellTests.fixture(self, tmp)
        root = root.resolve()
        simc, sigma, volatile = (Path(tmp) / name for name in ('simc', 'sigma', 'volatile'))
        simc.mkdir()
        sigma.mkdir()
        (simc / 'recon_hcana').mkdir()
        (simc / 'physics_iterate.f').write_text('legacy model')
        (simc / 'par.pl').write_text('legacy parameters')
        executable(simc / 'simc', '#!/bin/bash\nread -r s\nprintf legacy > "worksim/$s.bin"\n')
        executable(simc / 'util/root_tree/make_root_tree',
                   '#!/bin/bash\nread -r s\nprintf legacy > "../../worksim/$s.root"\n')
        for channel in ('neutron', 'delta', 'sidis'):
            for arm in ('right', 'left', 'center'):
                inp = root / 'input/backgrounds' / channel / ('Prod_Coin_Q4p4W2p74' + arm + '_highe.inp')
                inp.parent.mkdir(parents=True, exist_ok=True)
                inp.write_text(channel + arm)
        (volatile / 'worksim').mkdir(parents=True)
        for name in ('worksim', 'OUTPUTS', 'recon_hcana', 'CTP', 'util/root_tree', 'shms'):
            (sigma / name).mkdir(parents=True, exist_ok=True)
        (sigma / '.kaonlt-sigma0.json').write_text(json.dumps({'commit': p.REFERENCE_COMMIT, 'channel': 'sigma0'}))
        (sigma / 'CTP/Makefile.Unix').write_text('native CTP fixture')
        executable(sigma / 'simc', '''#!/usr/bin/env python3
import os, pathlib, sys
s=input(); r=pathlib.Path('.')
with open(os.environ['TRACE'],'a') as f: f.write('generator '+s+'\\n')
if os.environ.get('FAIL_STAGE')=='generator': sys.exit(7)
(r/'worksim'/(s+'.bin')).write_text('new binary')
for ext in ('hist','gen','geni'): (r/'OUTPUTS'/(s+'.'+ext)).write_text('new '+ext)
(r/'OUTPUTS'/(s+'_start_random_state.dat')).write_text('native random state')
''')
        executable(sigma / 'util/root_tree/make_root_tree', '''#!/usr/bin/env python3
import os, pathlib, sys
s=input()
with open(os.environ['TRACE'],'a') as f: f.write('converter '+s+'\\n')
if os.environ.get('FAIL_STAGE')=='converter': sys.exit(8)
if os.environ.get('FAIL_STAGE')!='missing-raw': pathlib.Path('../../worksim',s+'.root').write_text('new raw')
''')
        # Real staging functions, synthetic already-admitted payloads. Archive pin
        # and extraction behavior have independent tests above.
        payloads = {}
        data = p.load_manifest()
        for setting in data['settings']:
            prefix = setting['settings_member'].rsplit('/', 1)[0] + '/'
            payloads[setting['input_member']] = 'which_kaon=1; fixture'.encode().hex()
            for name in p.STAGE:
                raw = p.ARCHIVED_DESTRUCTOR if name == 'recon_hcana.C' else name.encode()
                payloads[prefix + name] = raw.hex()
            for name in data['common_tables']:
                payloads[prefix + name] = name.encode().hex()
        (root / 'payloads.json').write_text(json.dumps(payloads))
        executable(root / 'background_samples/prepare_ksigma0.py', f'''import sys,json,os
sys.path.insert(0,{str(REPO / 'background_samples')!r})
import prepare_ksigma0 as p
p.archive_payloads=lambda *a: {{k:bytes.fromhex(v) for k,v in json.load(open({str(root / 'payloads.json')!r})).items()}}
old=p.reconstruction_macro
p.reconstruction_macro=lambda raw,expected: old(raw,p.digest(raw))
if 'prepare' in sys.argv:
    with open(os.environ['TRACE'],'a') as f: f.write('prepare\\n')
sys.exit(p.main())
''')
        executable(root / 'src/setup/validate_ksigma0_output.py', '''import json,os,pathlib,sys
mode=sys.argv[1]
with open(os.environ['TRACE'],'a') as f: f.write('validator '+mode+'\\n')
if os.environ.get('FAIL_STAGE')==mode: sys.exit(6)
if mode=='runtime':
    pathlib.Path(sys.argv[3],'stem').write_text(sys.argv[4])
if mode=='validate':
    r=pathlib.Path(sys.argv[2]); s=(r/'stem').read_text()
    out=pathlib.Path(sys.argv[sys.argv.index('--output')+1])
    (out/(s+'_consumer.root')).write_text('identity clone')
    if os.environ.get('FAIL_STAGE')!='missing-validation': (r/'validation.json').write_text('{"scientific_acceptance":false}')
print('KSIGMA0_VALIDATOR={}')
''')
        tools = Path(tmp) / 'tools'
        members = 'thTest thTestParse thTestExecute thHandlers thParm thUtils thLoad thGroup thReport daVarRegister daVarRpcProc daVarHandlers daVarServ daVarRpc_svc daVarRpc_xdr daVarHashLib thTree'.split()
        executable(tools / 'make', f'''#!/usr/bin/env python3
import pathlib,sys,os,subprocess,time
a=sys.argv[1:]; r=pathlib.Path.cwd()
with open(os.environ['TRACE'],'a') as f: f.write('make '+str(r)+' '+' '.join(a)+'\\n')
if '-C' in a:
    r=pathlib.Path(a[a.index('-C')+1])
    assert a[-1]=='CTP/O.Linux/Linux/lib/libctp.a'
    r=r/'CTP'
    if os.environ.get('FAIL_STAGE')=='ctp-build': sys.exit(5)
    out=r/'O.Linux/Linux/lib'; out.mkdir(parents=True,exist_ok=True)
    link=r/'O.Linux/Makefile'
    if not link.exists(): link.symlink_to('../Makefile.Unix')
    members={members!r}
    if os.environ.get('FAIL_STAGE')=='ctp-incomplete': members=members[:-1]
    objects=[]
    for n in members:
        q=out/(n+'.o'); q.write_text(n); objects.append(str(q))
    lib=out/'libctp.a'
    if lib.exists(): lib.unlink()
    subprocess.run(['ar','qc',str(lib),*objects],check=True)
elif 'clean' not in a:
    if os.environ.get('FAIL_STAGE')=='build': sys.exit(5)
    if (r/'simc').exists(): (r/'physics_iterate.o').write_text('model object')
    for n in ('simc','make_root_tree'):
        q=r/n
        if q.exists(): q.touch()
''')
        executable(tools / 'root-config', '#!/bin/bash\necho "' + str(tools) + '"\n')
        # ROOTSYS/bin is prepended by the runner.
        (tools / 'bin').mkdir()
        executable(tools / 'bin/root', '''#!/usr/bin/env python3
import pathlib,sys,os,re
with open(os.environ['TRACE'],'a') as f: f.write('root '+' '.join(sys.argv[1:])+'\\n')
if os.environ.get('FAIL_STAGE')=='reconstruction': sys.exit(9)
if '"production"' in sys.argv[-1]: sys.exit(0)
if 'sigma0_reconstruct.C' not in sys.argv[-1]: sys.exit(73)  # object-valued historical result
if os.environ.get('FAIL_STAGE')=='interpreter-zero': sys.exit(22)
if os.environ.get('FAIL_STAGE')=='signal': os.kill(os.getpid(), 15)
stem=re.search(r'sigma0_reconstruct.C\\("[^"]+", "([^"]+)"',sys.argv[-1]).group(1)
assert pathlib.Path(stem+'.root').exists() and pathlib.Path(stem+'.hist').exists()
if os.environ.get('FAIL_STAGE') not in ('missing-recon', 'stale-recon'):
    pathlib.Path(stem+'_recon.root').write_text('new reconstruction')
if os.environ.get('FAIL_STAGE')=='stale-recon':
    pathlib.Path(stem+'_recon.root').write_text('old reconstruction')
    os.utime(stem+'_recon.root',(1,1))
if os.environ.get('FAIL_STAGE') in ('corrupt-recon','invalid-tree','recovered-recon'): sys.exit(24)
''')
        executable(tools / 'root', '#!/bin/bash\nexec "' + str(tools / 'bin/root') + '" "$@"\n')
        executable(tools / 'ldd', '#!/bin/bash\necho fixture-loader\n')
        fields = ['unused'] * 18
        for i, value in {0: volatile, 13: 'Kaon', 14: 'stub', 16: simc, 17: root}.items():
            fields[i] = str(value)
        trace = Path(tmp) / 'trace'
        env = {**os.environ, 'STUB_PATH_FIELDS': ','.join(fields),
               'PATH': str(tools) + ':' + os.environ['PATH'], 'TRACE': str(trace)}
        enabled = 'true' if mixed else 'false'
        conf = root / 'background_samples/background_samples.conf'
        conf.write_text(f'BACKGROUND_SIMC_PATH="{simc}"\nRUN_NEUTRON={enabled}\nRUN_DELTA={enabled}\nRUN_SIDIS={enabled}\nRUN_SIGMA0=true\nKSIGMA0_BASE="{sigma}"\nKSIGMA0_ARCHIVE="{Path(tmp) / "colleague.zip"}"\n')
        return root, sigma, volatile, env, trace

    def launch(self, root, env, epsilon='high', q2='4p4'):
        return subprocess.run(['bash', root / 'background_samples/set_BackgroundInput.sh', epsilon, q2, '2p74'],
                              env=env, capture_output=True, text=True)

    def write_launcher_config(self, root, sigma=None, *, sigma_only=False):
        config = REPO / 'background_samples/background_samples.conf'
        text = config.read_text().replace(
            '/u/group/c-kaonlt/USERS/${USER}/simc_gfortran_tmp', str(root.parent / 'simc'))
        if sigma_only:
            for channel in ('NEUTRON', 'DELTA', 'SIDIS'):
                text = text.replace(f'RUN_{channel}=true', f'RUN_{channel}=false')
            text = text.replace('RUN_SIGMA0=false', 'RUN_SIGMA0=true')
        if sigma is not None:
            text = text.replace('KSIGMA0_BASE=""', f'KSIGMA0_BASE="{sigma}"')
            archive = root.parent / 'colleague.zip'
            text = text.replace('KSIGMA0_ARCHIVE=""', f'KSIGMA0_ARCHIVE="{archive}"')
        (root / 'background_samples' / config.name).write_text(text)

    def test_sourced_default_config_and_missing_sigma_roles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root, sigma, _, env, trace = self.fixture(tmp)
            self.write_launcher_config(root)
            result = self.launch(root, env)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            launches = trace.read_text()
            self.assertEqual(launches.count('"production"'), 9)
            self.assertNotIn('prepare', launches)
            self.assertNotIn('generator Prod_', launches)
            self.assertEqual((Path(tmp) / 'simc/OUTPUTS').resolve().name, 'sidis')
            self.assertFalse((sigma / 'OUTPUTS').is_symlink())

            self.write_launcher_config(root, sigma_only=True)
            result = self.launch(root, env)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('configure KSIGMA0_ARCHIVE and KSIGMA0_BASE', result.stderr)
            self.assertEqual(trace.read_text(), launches)
            self.assertFalse((sigma / 'OUTPUTS').is_symlink())

    def test_exact_high_low_alias_and_reused_tree(self):
        for epsilon, count in (('high', 3), ('low', 2)):
            with self.subTest(epsilon=epsilon), tempfile.TemporaryDirectory() as tmp:
                root, sigma, volatile, env, trace = self.fixture(tmp)
                alias = Path(tmp) / 'alias'
                alias.symlink_to(sigma, target_is_directory=True)
                self.write_launcher_config(root, alias, sigma_only=True)
                for _ in range(1):
                    result = self.launch(root, env, epsilon)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                text = trace.read_text()
                self.assertEqual(text.count('prepare\n'), 1)
                self.assertNotIn('"production"', text)
                self.assertEqual(text.count('generator Prod_'), count)
                self.assertEqual(text.count('sigma0_reconstruct.C('), count)
                self.assertEqual(text.count('validator validate'), count)
                outputs = volatile / 'OUTPUT/Analysis/KaonLT/background_samples/sigma0'
                self.assertEqual(len(list(outputs.glob('*_consumer.root'))), count)
                self.assertFalse(list(outputs.glob('*/')))
                for stem in text.splitlines():
                    if stem.startswith('generator Prod_'):
                        name = stem.split()[1]
                        for suffix in v.PRODUCT_SUFFIXES:
                            self.assertTrue((outputs / (name + suffix)).is_file(), suffix)
                self.assertEqual((sigma / 'OUTPUTS').resolve(), outputs)
                prior = {p.name: p.read_bytes() for p in outputs.iterdir()}
                result = self.launch(root, env, epsilon)
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(prior, {p.name: p.read_bytes() for p in outputs.iterdir()})
                self.assertEqual(trace.read_text().count('generator Prod_'), count)
                self.assertTrue((sigma / 'CTP/O.Linux/Makefile').is_symlink())
                self.assertFalse((root / 'background_samples/simc_gfortran').exists())
                self.assertEqual((sigma / 'physics_iterate.f').read_text(), 'physics_iterate.f')
                self.assertEqual((sigma / 'recon_hcana/recon_hcana.C').read_bytes(), p.FILE_OWNED_DESTRUCTOR)

    def test_invalid_selection_overlap_and_escape_before_links(self):
        for failure in ('selection', 'overlap', 'escape'):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory() as tmp:
                root, sigma, volatile, env, trace = self.fixture(tmp)
                if failure == 'overlap':
                    conf = root / 'background_samples/background_samples.conf'
                    conf.write_text(conf.read_text().replace(str(sigma), str(Path(tmp) / 'simc')))
                if failure == 'escape':
                    (sigma / 'physics_iterate.f').symlink_to(Path(tmp) / 'outside')
                result = self.launch(root, env, q2='0p4' if failure == 'selection' else '4p4')
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse((root / 'background_samples/OUTPUTS').exists())
                self.assertNotIn('generator Prod_', trace.read_text() if trace.exists() else '')

    def test_flat_output_link_guard_and_all_product_collisions(self):
        for case in ('correct-alias', 'wrong-link', 'nonempty', 'other-escape', *v.PRODUCT_SUFFIXES):
            with self.subTest(case=case), tempfile.TemporaryDirectory() as tmp:
                root, sigma, volatile, env, trace = self.fixture(tmp)
                out = volatile / 'OUTPUT/Analysis/KaonLT/background_samples/sigma0'
                out.mkdir(parents=True)
                placeholder = sigma / 'OUTPUTS'
                if case in ('correct-alias', 'wrong-link'):
                    placeholder.rmdir()
                    referent = out if case == 'correct-alias' else Path(tmp) / 'old-output'
                    referent.mkdir(exist_ok=True)
                    (referent / 'historical.hist').write_text('preserve')
                    placeholder.symlink_to(referent, target_is_directory=True)
                    original_link = os.readlink(placeholder)
                elif case == 'nonempty':
                    (placeholder / 'historical.hist').write_text('preserve')
                elif case == 'other-escape':
                    (sigma / 'escape').symlink_to(Path(tmp), target_is_directory=True)
                else:
                    stem = 'Prod_Coin_Q4p4W2p74right_highe'
                    (out / (stem + case)).write_bytes(b'prior product')
                result = self.launch(root, env)
                if case in ('correct-alias', 'wrong-link'):
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertEqual((referent / 'historical.hist').read_text(), 'preserve')
                    self.assertEqual(placeholder.resolve(), out)
                    if case == 'correct-alias': self.assertEqual(os.readlink(placeholder), original_link)
                else:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertNotIn('generator Prod_', trace.read_text() if trace.exists() else '')
                    if case == 'nonempty': self.assertEqual((placeholder / 'historical.hist').read_text(), 'preserve')
                    if case in v.PRODUCT_SUFFIXES: self.assertEqual((out / (stem + case)).read_bytes(), b'prior product')

    def test_sigma_output_and_log_physical_destinations_before_writes(self):
        cases = [(role, None, None, None) for role in
                 ('output', 'log', 'output-background-escape', 'log-background-escape',
                  'output-background-root', 'log-background-root', 'facility-aliases')]
        cases += [('legacy-overlap', kind, channel, relation)
                  for kind in ('output', 'log') for channel in ('neutron', 'delta', 'sidis')
                  for relation in ('equal', 'descendant', 'ancestor')]
        for role, kind, channel, relation in cases:
            with self.subTest(role=role, kind=kind, channel=channel, relation=relation), tempfile.TemporaryDirectory() as tmp:
                root, sigma, volatile, env, trace = self.fixture(tmp)
                output_base = volatile / 'OUTPUT/Analysis/KaonLT/background_samples'
                output_base.mkdir(parents=True)
                if role == 'facility-aliases':
                    facility_logs = Path(tmp) / 'facility-logs'
                    facility_logs.mkdir()
                    (root / 'log').symlink_to(facility_logs, target_is_directory=True)
                    volatile_alias = Path(tmp) / 'volatile-alias'
                    volatile_alias.symlink_to(volatile, target_is_directory=True)
                    fields = env['STUB_PATH_FIELDS'].split(',')
                    fields[0] = str(volatile_alias)
                    env['STUB_PATH_FIELDS'] = ','.join(fields)
                log_base = root / 'log/background_samples'
                log_base.mkdir(parents=True)
                output, logs = output_base / 'sigma0', log_base / 'sigma0'
                if role == 'output':
                    output.symlink_to(Path(tmp) / 'simc', target_is_directory=True)
                elif role == 'log':
                    logs.symlink_to(Path(tmp) / 'simc', target_is_directory=True)
                elif role in ('output-background-escape', 'log-background-escape'):
                    target = volatile / 'other-output' if role.startswith('output') else root / 'log/other-log'
                    target.mkdir()
                    (output if role.startswith('output') else logs).symlink_to(target, target_is_directory=True)
                elif role in ('output-background-root', 'log-background-root'):
                    (output if role.startswith('output') else logs).symlink_to(
                        output_base if role.startswith('output') else log_base, target_is_directory=True)
                elif role == 'legacy-overlap':
                    base, destination = (output_base, output) if kind == 'output' else (log_base, logs)
                    legacy = base / channel
                    if relation == 'ancestor':
                        destination.mkdir()
                        legacy.symlink_to(destination / 'legacy-child', target_is_directory=True)
                    else:
                        legacy.mkdir()
                        target = legacy if relation == 'equal' else legacy / 'sigma-child'
                        destination.symlink_to(target, target_is_directory=True)
                else:
                    (output_base / 'sigma-store').mkdir()
                    (log_base / 'sigma-store').mkdir()
                    output.symlink_to(output_base / 'sigma-store', target_is_directory=True)
                    logs.symlink_to(log_base / 'sigma-store', target_is_directory=True)
                protected = Path(tmp) / 'simc'
                before = {f.relative_to(protected): f.read_bytes() for f in protected.rglob('*') if f.is_file()}
                def snapshot():
                    return {f.relative_to(tmp): ('link', os.readlink(f)) if f.is_symlink() else
                            ('file', f.read_bytes()) if f.is_file() else ('directory',)
                            for f in Path(tmp).rglob('*')}
                before_launch = snapshot()
                fields=env['STUB_PATH_FIELDS'].split(',')
                roles=dict(VOLATILEPATH=fields[0],ANATYPE=fields[13],LTANAPATH=fields[17],SIMCPATH=fields[16],
                           BACKGROUND_SIMC_PATH=str(Path(tmp)/'simc'),KSIGMA0_BASE=str(sigma))
                if role=='facility-aliases': self.assertEqual(v.admitted_output(output,roles),output.resolve())
                else:
                    with self.assertRaises(ValueError):v.admitted_output(output,roles)
                self.assertEqual(before_launch,snapshot(),'validator destination admission must not write')
                result = self.launch(root, env)
                if role == 'facility-aliases':
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertEqual(len(list(output.resolve().glob('*_consumer.root'))), 3)
                    self.assertEqual(len(list(logs.resolve().glob('*/generator.log'))), 3)
                    self.assertTrue(output.is_symlink() and logs.is_symlink() and (root / 'log').is_symlink())
                else:
                    self.assertNotEqual(result.returncode, 0, 'unsafe destination accepted')
                    self.assertFalse(trace.exists(), 'destination rejection must precede preparation')
                    self.assertFalse((Path(tmp) / 'sigma.lock').exists())
                    self.assertFalse((root / 'background_samples/OUTPUTS').exists())
                    self.assertEqual(before_launch, snapshot(), 'rejection must precede all writes')
                self.assertEqual(before, {f.relative_to(protected): f.read_bytes()
                                         for f in protected.rglob('*') if f.is_file()})

    def test_mixed_preserves_all_three_legacy_models_and_routes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root, sigma, volatile, env, trace = self.fixture(tmp, mixed=True)
            result = self.launch(root, env)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            base = volatile / 'OUTPUT/Analysis/KaonLT/background_samples'
            for channel in ('neutron', 'delta', 'sidis'):
                self.assertEqual(len(list((base / channel).glob('*.root'))), 3)
            self.assertEqual(len(list((base / 'sigma0').glob('*_consumer.root'))), 3)
            simc = Path(tmp) / 'simc'
            self.assertEqual((simc / 'physics_iterate.f').read_text(), 'legacy model')
            self.assertEqual((simc / 'par.pl').read_text(), 'legacy parameters')
            self.assertEqual((simc / 'input').readlink(), root / 'input/backgrounds/sidis')
            self.assertEqual(trace.read_text().count('"production"'), 9)

    def test_native_failures_and_missing_products_never_complete(self):
        for stage in ('ctp-build', 'ctp-incomplete', 'build', 'generator', 'converter', 'missing-raw',
                      'reconstruction', 'interpreter-zero', 'signal', 'missing-recon', 'stale-recon',
                      'corrupt-recon', 'invalid-tree', 'recovered-recon', 'producer-products', 'validate'):
            with self.subTest(stage=stage), tempfile.TemporaryDirectory() as tmp:
                root, sigma, volatile, env, trace = self.fixture(tmp)
                result = self.launch(root, {**env, 'FAIL_STAGE': stage})
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertEqual(list(volatile.rglob('receipt.json')), [])
                self.assertTrue(list((root / 'log/background_samples/sigma0').rglob('*.log')))
                self.assertFalse(list(volatile.rglob('*_consumer.root')))
                expected={'reconstruction':9,'interpreter-zero':22,'signal':143,
                          'corrupt-recon':24,'invalid-tree':24,'recovered-recon':24}
                if stage in expected:
                    statuses=list((root/'log/background_samples/sigma0').rglob('reconstruction.status'))
                    self.assertTrue(statuses)
                    self.assertEqual({p.read_text().strip() for p in statuses},{str(expected[stage])})


class StagingTests(unittest.TestCase):
    @unittest.skipUnless(os.name == 'posix', 'Linux provisioning fixture')
    def test_first_use_missing_pin_loads_published_ref_or_compatible_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp).resolve()
            published, installed = directory / 'published.git', directory / 'installed.git'
            for repository in (published, installed):
                subprocess.run(['git', 'init', '--bare', '-q', repository], check=True)
            git = ['git', '-C', str(published)]
            blob = subprocess.check_output(git + ['hash-object', '-w', '--stdin'], input=b'committed model\n').strip()
            tree = subprocess.check_output(git + ['mktree'], input=b'100755 blob ' + blob + b'\tmodel.f\n').strip()
            author = {**os.environ, 'GIT_AUTHOR_NAME': 'Fixture', 'GIT_AUTHOR_EMAIL': 'fixture@example.invalid',
                      'GIT_COMMITTER_NAME': 'Fixture', 'GIT_COMMITTER_EMAIL': 'fixture@example.invalid'}
            commit = subprocess.check_output(git + ['commit-tree', tree.decode(), '-m', 'fixture'], env=author).decode().strip()
            subprocess.run(git + ['update-ref', 'refs/heads/LTSep_Analysis_2024_kaon_xsects', commit], check=True)
            before = {f.relative_to(installed): f.read_bytes() for f in installed.rglob('*') if f.is_file()}
            # A local transport substitutes for the established published URL;
            # the helper must clone its named ref and export the exact pin.
            with patch.object(p, 'REFERENCE_COMMIT', commit), \
                    patch.object(p, 'REFERENCE_URL', str(published), create=True):
                root = directory / 'sigma'
                p.provision(root, installed)
                self.assertEqual((root / 'model.f').read_bytes(), b'committed model\n')
                self.assertTrue(os.access(root / 'model.f', os.X_OK))
                self.assertFalse((root / '.git').exists())
                with patch.object(p.subprocess, 'check_output', side_effect=AssertionError('tree exported twice')):
                    p.provision(root, installed)
                compatible = directory / 'compatible'
                subprocess.run(['git', 'clone', '-q', '--branch', 'LTSep_Analysis_2024_kaon_xsects',
                                published, compatible], check=True)
                (compatible / 'model.f').write_bytes(b'dirty working installation\n')
                with patch.object(p.subprocess, 'run', wraps=subprocess.run) as calls:
                    p.provision(directory / 'sigma-compatible', compatible)
                self.assertFalse(any('clone' in call.args[0] for call in calls.call_args_list))
                self.assertEqual((directory / 'sigma-compatible/model.f').read_bytes(), b'committed model\n')
                self.assertEqual((compatible / 'model.f').read_bytes(), b'dirty working installation\n')
            self.assertEqual(before, {f.relative_to(installed): f.read_bytes()
                                      for f in installed.rglob('*') if f.is_file()})

    def test_consumer_binding_cannot_be_enabled_during_generation(self):
        with patch.dict(os.environ, {'LT_BG_SIGMA0_CENTER_HIGH_ROOT': '/external'}):
            with self.assertRaisesRegex(p.AdmissionError, 'bindings must remain unset'):
                p.main(['select', '--epsilon', 'high', '--q2', '4p4', '--w', '2p74'])

    @unittest.skipUnless(os.environ.get('KSIGMA0_TEST_REFERENCE'), 'pinned SIMC object repository not configured')
    def test_actual_pin_export_and_native_ctp_makefile_alias(self):
        source = Path(os.environ['KSIGMA0_TEST_REFERENCE'])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve() / 'sigma'
            p.provision(root, source)
            for name in ('CTP/Makefile', 'CTP/Makefile.Unix', 'Makefile', 'util/root_tree/Makefile'):
                expected = subprocess.check_output(['git', '-C', source, 'show', p.REFERENCE_COMMIT + ':' + name])
                self.assertEqual((root / name).read_bytes(), expected)
            subprocess.run(['make', '-C', root / 'CTP', 'O.Linux'], check=True, capture_output=True)
            subprocess.run(['make', '-C', root / 'CTP', 'O.Linux/Makefile'], check=True, capture_output=True)
            self.assertEqual(os.readlink(root / 'CTP/O.Linux/Makefile'), '../Makefile.Unix')
            p.safe_tree(root)

    def test_selection_and_contained_native_aliases(self):
        self.assertEqual(len(p.settings_for('high', '4p4', '2p74')[1]), 3)
        self.assertEqual(len(p.settings_for('low', '4p4', '2p74')[1]), 2)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            (root / 'CTP/O.Linux').mkdir(parents=True)
            (root / 'CTP/Makefile.Unix').write_text('native')
            (root / 'CTP/O.Linux/Makefile').symlink_to('../Makefile.Unix')
            p.safe_tree(root)
            (root / 'escape').symlink_to(root.parent)
            with self.assertRaisesRegex(p.AdmissionError, 'escaping'):
                p.safe_tree(root)

    def test_provision_reads_git_objects_once_and_never_dirty_source(self):
        archive = io.BytesIO()
        import tarfile
        with tarfile.open(fileobj=archive, mode='w') as tar:
            member = tarfile.TarInfo('model.f'); member.size = 9; member.mode = 0o755
            tar.addfile(member, io.BytesIO(b'committed'))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve() / 'sigma'
            with patch.object(p.subprocess, 'check_output', return_value=archive.getvalue()) as git:
                p.provision(root, Path('/configured-source'))
                p.provision(root, Path('/configured-source'))
            git.assert_called_once_with(['git', '-C', '/configured-source', 'archive', p.REFERENCE_COMMIT],
                                        stderr=subprocess.PIPE)
            self.assertEqual((root / 'model.f').read_bytes(), b'committed')


if __name__ == '__main__':
    unittest.main()
