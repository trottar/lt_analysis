#!/usr/bin/env python3
"""Lossless generation adapter only; no production weights, bindings or cuts.

ROOT is imported only by runtime probe or validation. Pure helpers support local
deterministic tests; they do not establish ROOT, detector or physical acceptance.
Coordinates follow the unchanged archived macro: Q2/t GeV^2 (t signed), W/MM
GeV, phipq radians, target/focal positions cm, slopes radians, delta percent.
"""
from array import array
import argparse
import hashlib
import json
import math
import os
import signal
import tempfile
from types import SimpleNamespace
from pathlib import Path
import re
import struct
import sys
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(text, pattern):
    matches = re.findall(pattern + r'\s*=\s*([-+0-9.eEdD]+)', text, re.I)
    require(len(matches) == 1, 'missing/ambiguous sidecar field: ' + pattern)
    value = float(matches[0].replace('D', 'e').replace('d', 'e'))
    require(math.isfinite(value), 'nonfinite sidecar field')
    return value


def parse_hist(text, requested=200000):
    require('producing a SIGMA0' in text and "H(e,e'K)" in text, 'wrong reaction sidecar')
    for flag, expected in {'doing_kaon': 'T', 'doing_pion': 'F', 'doing_delta': 'F',
                           'doing_semi': 'F', 'doing_phsp': 'F', 'doing_hydkaon': 'T',
                           'doing_decay': 'T', 'using_rad': 'T', 'mc_smear': 'T',
                           'using_Eloss': 'T', 'correct_Eloss': 'T'}.items():
        values = re.findall(r'\b' + flag + r'\s*=\s*([TF])\b', text)
        require(values == [expected], 'wrong/missing reaction flag: ' + flag)
    require(number(text, r'\bwhich_kaon') == 1, 'wrong recoil selector')
    ngen = number(text, r'\bNgen\s*\(request\)')
    ncontribute = number(text, r'\bNcontribute')
    normfac = number(text, r'\bnormfac')
    require(ngen == requested and ncontribute == requested and normfac > 0,
            'incomplete generation/normalization fields')
    mass = re.findall(r'Mrec_struc\s*=\s*([-+0-9.eEdD]+)\s*MeV', text)
    require(len(mass) == 1 and abs(float(mass[0].replace('D', 'e')) - 1192.64) < 0.02,
            'Sigma0 recoil mass not verified')
    return {'Ngen_requested': int(ngen), 'Ncontribute': int(ncontribute), 'normfac': normfac,
            'recoil_MeV': float(mass[0]), 'Ebeam_MeV': number(text, r'\bEbeam')}


FP = ('hsdelta', 'hsxptar', 'hsyptar', 'hsytar', 'hsxfp', 'hsxpfp', 'hsyfp', 'hsypfp',
      'ssdelta', 'ssxptar', 'ssyptar', 'ssytar', 'ssxfp', 'ssxpfp', 'ssyfp', 'ssypfp')
IMMUTABLE = FP + ('Weight', 'fry', 'radphot', 'Q2i', 'Wi', 'ti', 'Mhadron')
REQUIRED = FP + ('Weight', 'Q2', 'W', 't', 'phipq', 'missmass',
                 'phgcer_x_det', 'phgcer_y_det', 'paero_x_det', 'paero_y_det')


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def detector_axis(position, slope, z):
    # All three operands in the archived common buffer are Float_t. Match
    # multiplication and addition rounding, not a double-precision surrogate.
    return f32(position + f32(f32(z) * slope))


def tray(row, stem):
    # Archived buffer stores these derived axes as Float_t before comparison.
    x = detector_axis(row['ssxfp'], row['ssxpfp'], 231.0)
    y = detector_axis(row['ssyfp'], row['ssypfp'], 231.0)
    tight = any(k in stem for k in ('Q4p4W2p74', 'Q3p0W3p14', 'Q5p5W3p02'))
    xlim, ylim = (45., 30.) if tight else (55., 50.)
    return -xlim < x < xlim and -ylim < y < ylim


def check_rows(raw, reconstructed, stem):
    """Independent surviving membership/order and unchanged detector/Weight check."""
    reconstructed = iter(reconstructed)
    weights = []
    membership = hashlib.sha256()
    raw_count = 0
    for i, before in enumerate(raw):
        raw_count += 1
        if not tray(before, stem):
            continue
        after = next(reconstructed, None)
        require(after is not None, 'surviving count mismatch/empty')
        for name in IMMUTABLE:
            require(math.isfinite(before[name]) and before[name] == after[name],
                    'surviving event identity/Weight mismatch: ' + name)
        membership.update(struct.pack('<Q', i))
        weights.append(after['Weight'])
    require(weights and next(reconstructed, None) is None, 'surviving count mismatch/empty')
    sumw2 = math.fsum(w * w for w in weights)
    require(math.isfinite(sumw2) and sumw2 > 0, 'invalid/zero Weight Sumw2')
    return {'raw_entries': raw_count, 'surviving_entries': len(weights),
            'membership_sha256': membership.hexdigest(), 'sum_Weight': math.fsum(weights),
            'sumw2_Weight': sumw2, 'native_Weight_preserved': True}


def branch_names(tree):
    names = [b.GetName() for b in tree.GetListOfBranches()]
    require(len(set(names)) == len(names), 'duplicate ROOT branches')
    return names


def scalar_types(tree, names):
    for name in names:
        leaf = tree.GetLeaf(name)
        require(leaf and leaf.GetLenStatic() == 1 and not leaf.GetLeafCount() and
                leaf.GetTypeName() in ('Float_t', 'Double_t'), 'missing/incompatible scalar branch: ' + name)


def rows(tree, names):
    """Stream entries; do not materialize hundreds of MB of per-row dictionaries."""
    scalar_types(tree, names)
    for i in range(tree.GetEntries()):
        require(tree.GetEntry(i) > 0, 'unreadable ROOT entry')
        row = {n: float(getattr(tree, n)) for n in names}
        require(all(math.isfinite(v) for v in row.values()), 'nonfinite ROOT branch')
        yield row


def open_tree(ROOT, path):
    handle = ROOT.TFile.Open(str(path), 'READ')
    require(handle and not handle.IsZombie() and not handle.TestBit(ROOT.TFile.kRecovered), 'unreadable/recovered ROOT artifact')
    tree = handle.Get('h10')
    require(tree and tree.InheritsFrom('TTree') and tree.GetEntries() > 0, 'missing/empty ROOT h10')
    return handle, tree


def clone_identity(ROOT, source, target):
    """Separate complete clone, one exact Weight identity branch; never reweight."""
    require(not target.exists(), 'consumer candidate already exists')
    require('iter_weight' not in branch_names(source), 'unexpected existing iter_weight')
    output = ROOT.TFile.Open(str(target), 'CREATE')
    require(output and not output.IsZombie(), 'cannot create separate consumer candidate')
    try:
        output.cd()
        cloned = source.CloneTree(0)
        value = array('d', [0.])
        branch = cloned.Branch('iter_weight', value, 'iter_weight/D')
        require(branch, 'iter_weight creation failed')
        for i in range(source.GetEntries()):
            require(source.GetEntry(i) > 0, 'source entry unreadable')
            value[0] = float(source.Weight)
            require(cloned.Fill() > 0, 'clone fill failed')
        require(cloned.Write() > 0, 'clone write failed')
    finally:
        output.Close()


def root_identity(ROOT):
    """Identity of the imported validator runtime, without reading event data."""
    paths = set()
    with open('/proc/self/maps', encoding='utf-8') as maps:
        for line in maps:
            if '/libCore.so' in line:
                paths.add(str(Path(line.split(None, 5)[5].strip()).resolve(strict=True)))
    require(len(paths) == 1, 'PyROOT loaded core library unavailable/ambiguous')
    core = paths.pop()
    module = str(Path(ROOT.__file__).resolve(strict=True))
    return {'version_int': int(ROOT.gROOT.GetVersionInt()), 'module': module, 'core': core}



def weight_support(weights):
    values = list(weights)
    result = dict(count=len(values), sum_positive_Weight=math.fsum(w for w in values if w > 0),
                  sum_negative_Weight=math.fsum(w for w in values if w < 0),
                  sum_Weight=math.fsum(values), sum_abs_Weight=math.fsum(abs(w) for w in values),
                  sumw2_Weight=math.fsum(w*w for w in values))
    require(all(math.isfinite(v) for v in result.values()), 'nonfinite weighted support')
    return result


def support_closure(total, parts):
    for key, expected in total.items():
        actual = math.fsum(p[key] for p in parts)
        tolerance = 4 * len(parts) * math.ulp(max([abs(p[key]) for p in parts] + [abs(expected)]))
        require(actual == expected if key == 'count' else
                math.isclose(actual, expected, rel_tol=1e-12, abs_tol=tolerance),
                'weighted support closure failed: ' + key)


def downstream_selection(stem, analysis_json=None):
    """Read an existing ordinary analysis payload; never infer polygon/bin edges.

    The optional path is an existing analysis JSON, not a new input protocol.
    Default discovery uses the same configured OUTPATH and saved-analysis naming.
    Missing/ambiguous context blocks downstream assessment, not native integrity.
    """
    repo = Path(__file__).resolve().parents[2]
    match = re.fullmatch(r'Prod_Coin_Q(\dp\d)W(\dp\d{2})(left|right|center)_(lowe|highe)', stem)
    require(match, 'unknown canonical setting')
    q2, w, arm, eps = match.groups()
    if analysis_json is None:
        fields = subprocess.check_output([sys.executable, str(repo / 'farm_env/print_ltsep_path_fields.py'),
                                          str(repo)], text=True, stderr=subprocess.PIPE).strip().split(',')
        require(len(fields) == 18, 'missing configured OUTPATH for downstream assessment')
        out = Path(fields[6])
        excluded = ('_bg_opt_', '_correction_ledger', '_final_analysis_summary', '_frozen_manifest',
                    '_0th_iteration_input_bundle', '_epsilon_empirical_compare', '_bg_systematics_summary',
                    '_nonklambda_crosscheck')
        candidates = [p for base in (out / 'json', out)
                      for p in base.glob('kaon_*Q' + q2 + 'W' + w + '_' + eps + '.json')
                      if not any(token in p.name for token in excluded)]
        require(len(candidates) == 1, 'missing/ambiguous existing same-epsilon analysis JSON in configured OUTPATH')
        analysis_json = candidates[0]
    analysis_json = Path(analysis_json).resolve(strict=True)
    payload = json.loads(analysis_json.read_text())
    inp = payload.get('inpDict', {})
    require((inp.get('Q2'), inp.get('W'), str(inp.get('EPSSET', '')).removesuffix('e'), inp.get('ParticleType')) ==
            (q2, w, eps.removesuffix('e'), 'kaon'), 'downstream analysis setting mismatch')
    settings = [h for h in payload.get('histlist', []) if str(h.get('phi_setting', '')).lower() == arm]
    require(len(settings) == 1, 'missing/ambiguous same-arm saved analysis setting')
    t_edges, phi_edges = settings[0].get('t_bins'), settings[0].get('phi_bins')
    for edges in (t_edges, phi_edges):
        require(edges and len(edges) >= 2 and all(math.isfinite(x) for x in edges) and
                all(a < b for a, b in zip(edges, edges[1:])), 'missing/invalid existing canonical edges')
    for relative in ('src/cuts', 'src/utility', 'src/binning'):
        path = str(repo / relative)
        if path not in sys.path: sys.path.insert(0, path)
    import ROOT
    import apply_cuts
    from hgcer_hole import apply_HGCer_hole_cut, _hgcer_hole_path
    from binning_helpers import find_bin_index
    from background_config import BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX, BG_OPT_MM_PLOT_NBINS
    require(Path(apply_cuts.__file__).resolve() == repo / 'src/cuts/apply_cuts.py', 'unexpected production cut module')
    apply_cuts.set_val(inp)
    hole = apply_HGCer_hole_cut(q2, w, eps, arm)
    low = float(inp.get('bg_opt_mm_plot_min', BG_OPT_MM_PLOT_MIN))
    high = float(inp.get('bg_opt_mm_plot_max', BG_OPT_MM_PLOT_MAX))
    n = int(inp.get('bg_opt_mm_plot_nbins', BG_OPT_MM_PLOT_NBINS))
    require(n > 0 and math.isfinite(low) and math.isfinite(high) and low < high, 'invalid existing MM axis')
    axis = ROOT.TAxis(n, low, high)
    def accept(row):
        evt = SimpleNamespace(**row)
        full = apply_cuts.apply_simc_cuts(evt, inp['mm_min'], inp['mm_max'])
        broad = apply_cuts.apply_simc_sub_cuts(evt, inp['mm_min'], inp['mm_max'])
        outside = not hole.IsInside(evt.phgcer_x_det, evt.phgcer_y_det)
        return bool(full and outside), bool(broad and outside)
    def bins(row):
        t = find_bin_index(-row['t'], t_edges)
        phi = find_bin_index(row['phipq'] * (180. / math.pi), phi_edges)
        return t, phi, int(axis.FindFixBin(row['missmass']))
    identities = {str(path): file_hash(path) for path in
                  (analysis_json, repo / 'src/cuts/apply_cuts.py', repo / 'src/binning/binning_helpers.py',
                   repo / 'src/cuts/hgcer_hole.py', _hgcer_hole_path(q2, w, eps, arm),
                   repo / 'src/utility/pion_component_shapes.py', repo / 'src/utility/background_config.py')}
    return dict(accept=accept, bins=bins, nbins=n, identities=identities,
                context=dict(analysis_json=str(analysis_json), setting=arm, epsilon=eps,
                             t_edges=t_edges, phi_edges=phi_edges, mm_axis=[n, low, high],
                             mm_window=[inp['mm_min'], inp['mm_max']],
                             selection='apply_simc_cuts / apply_simc_sub_cuts AND outside existing HGCer hole',
                             coordinates='native -t; phipq*180/pi; signed missmass', source_sha256=identities))


def native_support(records, selection=None):
    """Lossless diagnostics, independent of acceptance; all sums retain signs."""
    native, downstream, spectra = {}, {}, {}
    extrema = {n: [math.inf, -math.inf] for n in ('t', 'missmass', 'ssdelta')}
    def add(store, key, weight): store.setdefault(key, []).append(weight)
    for row in records:
        require(all(math.isfinite(v) for v in row.values()), 'nonfinite native support')
        for name, bounds in extrema.items():
            bounds[0], bounds[1] = min(bounds[0], row[name]), max(bounds[1], row[name])
        t, mm = row['t'] >= 0, row['missmass'] <= 0
        delta = not -10 <= row['ssdelta'] <= 20
        extreme = row['t'] < -100 or row['missmass'] < -5
        groups = ['total', 'tmm_' + ('both' if t and mm else 't_only' if t else 'mm_only' if mm else 'neither'),
                  'cross_t%d_mm%d_delta%d_extreme%d' % (t, mm, delta, extreme)]
        groups += [name for name, yes in [('t_nonnegative', t), ('mm_nonpositive', mm),
                    ('intersection', t and mm), ('union', t or mm), ('ssdelta_le_minus100', row['ssdelta'] <= -100),
                    ('delta_outside_SHMS', delta), ('extreme', extreme)] if yes]
        weight = row['Weight']
        for group in groups: add(native, group, weight)
        if selection is None: continue
        full, broad = selection['accept'](row)
        require(not full or broad, 'MM-window population is not a subset of broad selection')
        ti, pi, mi = selection['bins'](row)
        for group in groups:
            for path, retained in (('broad', broad), ('mm_window', full)):
                add(downstream, (group, path, 'retained' if retained else 'rejected'), weight)
            if broad:
                region = 'underflow' if mi == 0 else 'overflow' if mi == selection['nbins'] + 1 else 'in_range'
                add(downstream, (group, 'broad', region), weight)
                scopes = ['setting', 'outside_t' if ti is None else 't_bin' + str(ti + 1)]
                if ti is not None: scopes.append('t_bin%d/%s' % (ti+1, 'outside_phi' if pi is None else 'phi_bin'+str(pi+1)))
                for scope in scopes: add(spectra, (group, scope, mi), weight)
    names = ['total', 't_nonnegative', 'mm_nonpositive', 'intersection', 'union', 'ssdelta_le_minus100',
             'delta_outside_SHMS', 'extreme', 'tmm_both', 'tmm_t_only', 'tmm_mm_only', 'tmm_neither']
    native = {g: weight_support(native.get(g, [])) for g in set(names) | set(native)}
    support_closure(native['total'], [native['tmm_' + g] for g in ('both', 't_only', 'mm_only', 'neither')])
    support_closure(native['total'], [v for g,v in native.items() if g.startswith('cross_')])
    result = dict(extrema=extrema, groups=native, disjoint_closure=True,
                  diagnostic_thresholds_only=True, downstream=dict(status='BLOCKED', reason='same-setting analysis context unavailable'))
    if selection is not None:
        report = {}
        for g in native:
            report[g] = {}
            for path in ('broad', 'mm_window'):
                states = ('retained', 'rejected', 'in_range', 'underflow', 'overflow') if path == 'broad' else ('retained', 'rejected')
                report[g][path] = {state: weight_support(downstream.get((g,path,state), [])) for state in states}
                support_closure(native[g], [report[g][path][state] for state in ('retained','rejected')])
            support_closure(report[g]['broad']['retained'], [report[g]['broad'][state] for state in ('in_range','underflow','overflow')])
        binned = {}
        for (group, scope, bin_index), weights in spectra.items():
            binned.setdefault(group, {}).setdefault(scope, {})[str(bin_index)] = weight_support(weights)
        zero = weight_support([])
        for scopes in binned.values():
            indices = {i for bins in scopes.values() for i in bins}
            parents = [key for key in scopes if key != 'setting' and '/' not in key]
            for i in indices:
                support_closure(scopes.get('setting', {}).get(i, zero), [scopes[key].get(i, zero) for key in parents])
                for parent in parents:
                    if parent == 'outside_t': continue
                    children = [key for key in scopes if key.startswith(parent + '/')]
                    support_closure(scopes[parent].get(i, zero), [scopes[key].get(i, zero) for key in children])
        normalizers = {scope: math.fsum(v['sum_Weight'] for i,v in bins.items() if 1 <= int(i) <= selection['nbins'])
                       for scope,bins in binned.get('total', {}).items()
                       if scope != 'outside_t' and not scope.endswith('/outside_phi')}
        for group, scopes in binned.items():
            for scope, bins in scopes.items():
                integral = normalizers.get(scope)
                for values in bins.values():
                    values['normalized_contribution'] = values['sum_Weight']/integral if integral is not None and integral > 0 else None
                    values['normalized_variance'] = values['sumw2_Weight']/(integral*integral) if integral is not None and integral > 0 else None
        require(all(file_hash(Path(p)) == sha for p,sha in selection['identities'].items()), 'downstream source changed during validation')
        result['downstream'] = dict(status='SOURCE VERIFIED', context=selection['context'], groups=report,
                  broad_spectra=binned, normal_bin_signed_denominators=normalizers,
                  flow_bins=[0, selection['nbins']+1], sparse_omitted_bins_are_zero=True, bin_closure=True,
                  normalization='existing setting/parent/cell normal-bin signed Integral > 0; scale including flows once; outside_t/phi support stays raw',
                  fit_inputs='existing setting/parent/cell broad spectra; no new fit or scientific use',
                  scientific_use='BLOCKED pending all three retained high samples and scientific review', disjoint_closure=True)
    return result


def validate_attempt(root, receipt, output=None, analysis_json=None, before_publish=None, publish=None):
    import ROOT
    require(root_identity(ROOT) == receipt['root_runtime']['pyroot'],
            'validator ROOT identity changed since pre-generation admission')
    stem = receipt['stem']
    recon = output if output is not None else root / 'recon_hcana'
    output = output or root / 'OUTPUTS'
    try:
        selection = downstream_selection(stem, analysis_json)
        blocker = None
    except (ValueError, OSError, ImportError, subprocess.CalledProcessError) as error:
        selection, blocker = None, str(error)
    def publish_checked(staged, final, result):
        if blocker: result['native_support']['downstream']['reason'] = blocker
        publish(staged, final, result)
    result = validate_products(output / (stem + '.hist'), recon / (stem + '.root'),
                             recon / (stem + '_recon.root'), output / (stem + '_consumer.root'), stem, selection, before_publish, publish_checked if publish is not None else None)
    if blocker: result['native_support']['downstream']['reason'] = blocker
    return result


def validate_products(hist_path, raw_path, recon_path, candidate, stem, selection=None, before_publish=None, publish=None):
    """Same event/weight checker for fresh flat delivery or existing products."""
    import ROOT
    require(not candidate.exists() and not candidate.is_symlink(), 'consumer candidate already exists')
    source_hashes = {p: file_hash(p) for p in (hist_path, raw_path, recon_path)}
    hist = parse_hist(hist_path.read_text())
    raw_file, raw = open_tree(ROOT, raw_path)
    recon_file, reconstructed = open_tree(ROOT, recon_path)
    candidate_file = None
    final_candidate = candidate
    staged = tempfile.TemporaryDirectory(prefix='.sigma0-validation-', dir=candidate.parent)
    candidate = Path(staged.name) / candidate.name
    try:
        result = check_rows(rows(raw, IMMUTABLE), rows(reconstructed, IMMUTABLE), stem)
        require(result['raw_entries'] == hist['Ncontribute'], 'converter/generator count mismatch')
        support = {n: [math.inf, -math.inf] for n in ('Q2', 'W', 't', 'phipq', 'missmass', 'ssdelta')}
        phi_bound = f32(math.pi) if reconstructed.GetLeaf('phipq').GetTypeName() == 'Float_t' else math.pi
        for row in rows(reconstructed, REQUIRED):
            require(0 < row['Q2'] < 4 * (hist['Ebeam_MeV'] / 1000.) ** 2 and
                    0 < row['W'] < hist['Ebeam_MeV'] / 1000. + 0.938272 and
                    -phi_bound <= row['phipq'] <= phi_bound, 'incompatible kinematic coordinates/support')
            for axis in ('x', 'y'):
                pos, slope = ('ssxfp', 'ssxpfp') if axis == 'x' else ('ssyfp', 'ssypfp')
                require(row['phgcer_' + axis + '_det'] == detector_axis(row[pos], row[slope], 156.27) and
                        row['paero_' + axis + '_det'] == detector_axis(row[pos], row[slope], 231.0),
                        'detector coordinate definition mismatch')
            for name, bounds in support.items():
                bounds[0], bounds[1] = min(bounds[0], row[name]), max(bounds[1], row[name])
        native = native_support(rows(reconstructed, REQUIRED), selection)
        clone_identity(ROOT, reconstructed, candidate)
        candidate_file, copy = open_tree(ROOT, candidate)
        names = branch_names(reconstructed)
        require(set(branch_names(copy)) == set(names) | {'iter_weight'}, 'clone branch inventory mismatch')
        original_rows = rows(reconstructed, names)
        copied_rows = rows(copy, names + ['iter_weight'])
        require(reconstructed.GetEntries() == copy.GetEntries(), 'identity clone count mismatch')
        scalar_types(copy, ['iter_weight'])
        for name in names:
            require(reconstructed.GetLeaf(name).GetTypeName() == copy.GetLeaf(name).GetTypeName(),
                    'identity clone branch type mismatch')
        copied_weights = []
        for orig, copied in zip(original_rows, copied_rows):
            require(all(copied[n] == v for n, v in orig.items()) and
                    copied['iter_weight'] == orig['Weight'], 'lossy clone/weight mapping')
            copied_weights.append(copied['iter_weight'])
        require(math.fsum(w ** 2 for w in copied_weights) == result['sumw2_Weight'],
                'identity Sumw2 mismatch')
        result.update(stem=stem, histogram=hist, iter_weight_identity=True,
                      units={'Q2': 'GeV^2', 't': 'signed GeV^2', 'W': 'GeV',
                             'missmass': 'GeV; kaon hypothesis 0.493677', 'phipq': 'radians'},
                      support=support, native_support=native,
                      scientific_acceptance=False, consumer_binding_exported=False)
        require(all(file_hash(p) == sha for p,sha in source_hashes.items()), 'native source changed during validation')
        candidate_file.Close()
        candidate_file = None
        require(candidate.is_file() and not candidate.is_symlink() and candidate.stat().st_size > 0,
                'invalid checked consumer candidate')
        json.dumps(result, allow_nan=False)  # fail before publishing any nonfinite report
        if before_publish is not None: before_publish()
        result['source_products_sha256'] = {str(p): sha for p,sha in source_hashes.items()}
        if publish is None:
            os.link(candidate, final_candidate)  # standalone checker; CLI owns the pair
        else:
            publish(candidate, final_candidate, result)
        return result
    finally:
        if candidate_file:
            candidate_file.Close()
        recon_file.Close()
        raw_file.Close()
        staged.cleanup()


def report(text):
    matches = re.findall(r'^KSIGMA0_VALIDATOR=(.*)$', text, re.M)
    require(len(matches) == 1, 'missing/ambiguous validator report')
    return json.loads(matches[0])


def runtime(probe, root, stem, prefix):
    pyroot = report(probe.read_text())
    prefix = prefix.resolve(strict=True)
    for name in ('module', 'core'):
        require(prefix in Path(pyroot[name]).resolve().parents, 'PyROOT outside active ROOT')
    version = subprocess.check_output(['root-config', '--version'], text=True).strip()
    parts = re.fullmatch(r'(\d+)\.(\d+)[/.](\d+)', version)
    require(parts and pyroot['version_int'] == sum(int(v) * scale for v, scale in
            zip(parts.groups(), (10000, 100, 1))), 'ROOT/PyROOT version mismatch')
    expression = ('{ printf("KSIGMA0_VERSION=%d\\n", gROOT->GetVersionInt()); '
                  'FILE *f=fopen("/proc/self/maps","r"); char b[4096]; '
                  'while(f && fgets(b,sizeof(b),f)) if(strstr(b,"/libCore.so")) '
                  'printf("KSIGMA0_MAP=%s",b); if(f) fclose(f); }')
    output = subprocess.check_output(['root', '-n', '-l', '-b', '-q', '-e', expression], text=True)
    require(re.findall(r'^KSIGMA0_VERSION=(\d+)$', output, re.M) == [str(pyroot['version_int'])],
            'reconstruction ROOT version mismatch')
    cores = {str(Path(line.split(None, 5)[5]).resolve()) for line in
             re.findall(r'^KSIGMA0_MAP=(.*)$', output, re.M)}
    require(cores == {pyroot['core']}, 'reconstruction ROOT/PyROOT core mismatch')
    result = {'stem': stem, 'root_runtime': {'pyroot': pyroot}}
    (root / 'runtime.json').write_text(json.dumps(result) + '\n')
    return result


def loader(root, log):
    expected = json.loads((root / 'runtime.json').read_text())['root_runtime']['pyroot']['core']
    output = log.read_text()
    require(not re.search(r'=>\s*not found\b', output), 'converter dependency unavailable')
    cores = re.findall(r'^\s*libCore\.so(?:\.[^\s]+)?\s+=>\s+(/.*?)\s+\(0x[0-9a-fA-F]+\)', output, re.M)
    require(len(cores) == 1 and str(Path(cores[0]).resolve()) == expected,
            'converter ROOT/PyROOT core mismatch')
    return {'core': expected}


NATIVE_SUFFIXES = ('.root', '.hist', '.gen', '.geni')
PRODUCT_SUFFIXES = NATIVE_SUFFIXES + ('_start_random_state.dat', '_recon.root', '_consumer.root')


def file_hash(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def inventory(source, stem):
    manifest = Path(__file__).resolve().parents[2] / 'background_samples/ksigma0_inputs_manifest.json'
    require(stem in {s['canonical_stem'] for s in json.loads(manifest.read_text())['settings']},
            'unknown canonical Sigma setting')
    result = {}
    for suffix in PRODUCT_SUFFIXES:
        path = source / (stem + suffix)
        if path.exists():
            require(path.is_file() and not path.is_symlink() and path.stat().st_size > 0,
                    'invalid existing product: ' + str(path))
            result[path.name] = file_hash(path)
    return result


def launcher_roles():
    repo = Path(__file__).resolve().parents[2]
    fields = subprocess.check_output([sys.executable, str(repo / 'farm_env/print_ltsep_path_fields.py'),
                                      str(repo)], text=True, stderr=subprocess.PIPE).strip().split(',')
    names = ('VOLATILEPATH', 'ANALYSISPATH', 'HCANAPATH', 'REPLAYPATH', 'UTILPATH', 'PACKAGEPATH',
             'OUTPATH', 'ROOTPATH', 'SKIMPATH', 'REPORTPATH', 'CUTPATH', 'PARAMPATH', 'SCRIPTPATH',
             'ANATYPE', 'USER', 'HOST', 'SIMCPATH', 'LTANAPATH')
    require(len(fields) == len(names), 'missing launcher path roles')
    roles = dict(zip(names, fields))
    config = repo / 'background_samples/background_samples.conf'
    values = subprocess.check_output(['bash', '-c', 'set -e; source "$1"; printf "%s\\0%s\\0" '
        '"${BACKGROUND_SIMC_PATH:-$LTANAPATH/background_samples/simc_gfortran}" "${KSIGMA0_BASE:-}"',
        'sigma-paths', str(config)], env={**os.environ, **roles, 'REPO_ROOT': str(repo),
                                       'SCRIPT_DIR': str(config.parent)}).decode().split('\0')
    roles.update(BACKGROUND_SIMC_PATH=values[0], KSIGMA0_BASE=values[1])
    return roles


def admitted_output(output, roles):
    """Same physical role/legacy admission as the launcher, before any writes."""
    require(all(roles.get(n) for n in ('LTANAPATH', 'VOLATILEPATH', 'ANATYPE', 'SIMCPATH',
                                     'BACKGROUND_SIMC_PATH', 'KSIGMA0_BASE')), 'missing launcher path roles')
    analysis, volatile = Path(roles['LTANAPATH']).resolve(), Path(roles['VOLATILEPATH']).resolve()
    base = (Path(roles['VOLATILEPATH']) / 'OUTPUT/Analysis' / (roles['ANATYPE']+'LT') / 'background_samples').resolve()
    log_root = (analysis/'log').resolve()
    log_base = (analysis/'log/background_samples').resolve()
    sigma, log = (base/'sigma0').resolve(), (log_base/'sigma0').resolve()
    require(output.resolve() == sigma, 'products must be in the admitted flat Sigma destination: '+str(sigma))
    for parent, child, root in ((base, sigma, volatile), (log_base, log, log_root)):
        require(parent in child.parents and root in parent.parents and root in child.parents,
                'Sigma output/log must be strictly beneath its physical background root')
    def disjoint(a, b):
        require(a != b and a not in b.parents and b not in a.parents, 'overlapping Sigma destination')
    ordinary, production, dedicated = [Path(roles[n]).resolve() for n in ('BACKGROUND_SIMC_PATH','SIMCPATH','KSIGMA0_BASE')]
    for protected in (ordinary, production, analysis): disjoint(dedicated, protected)
    for destination in (base, sigma, log_base, log):
        for protected in (ordinary, production, dedicated): disjoint(destination, protected)
    for channel in ('neutron','delta','sidis'):
        for protected in ((base/channel).resolve(), (log_base/channel).resolve()):
            for destination in (sigma, log): disjoint(destination, protected)
    return sigma


def attempt_logs(root, stem, roles):
    macro = (root/'recon_hcana/recon_hcana.C').resolve()
    logs = Path(roles['LTANAPATH']) / 'log/background_samples/sigma0'
    def bound_log(directory):
        path = directory/'reconstruction.log'
        if not path.is_file(): return False
        text = path.read_text()
        paths = re.findall(r'(/[^\"\n()]*recon_hcana/recon_hcana\.C)', text)
        return stem in text and any(Path(p).resolve() == macro for p in paths)
    matches = [d for d in logs.glob(stem+'.*') if bound_log(d)]
    require(len(matches) == 1, 'missing/ambiguous logs for retained JOB and stem')
    return matches[0]


def producer_products(root, output):
    """Called only by the ongoing producer, never to certify historical samples.

    Extend existing runtime metadata and stage logs; no separate provenance file.
    Historical attempts without the successful stage statuses cannot be stamped.
    """
    context = json.loads((root/'runtime.json').read_text())
    roles = launcher_roles()
    output = admitted_output(output, roles)
    stem = context['stem']
    logs = attempt_logs(root, stem, roles)
    require('producer_products' not in context, 'existing producer identity preserved')
    for stage in ('generator','converter','reconstruction'):
        status = logs/(stage+'.status')
        require(status.is_file() and status.read_text().strip() == '0',
                'producer-only identity capture requires successful current stages; do not stamp retained attempts')
    found = inventory(output, stem)
    require(all(stem+x in found for x in NATIVE_SUFFIXES+('_recon.root',)), 'missing producer products')
    require(stem+'_consumer.root' not in found, 'existing consumer preserved')
    started = (root/'started').stat().st_mtime_ns
    require(all((output/name).stat().st_mtime_ns > started for name in found), 'stale producer product')
    identity = dict(stem=stem, job=str(root.resolve()), output=str(output), products=found)
    context['producer_products'] = identity
    with tempfile.TemporaryDirectory(prefix='.sigma-runtime-', dir=root) as temporary:
        staged = Path(temporary)/'runtime.json'
        staged.write_text(json.dumps(context, allow_nan=False)+'\n')
        os.replace(staged, root/'runtime.json')
    return identity


def attempt_sources(root, output, context):
    """Bind the retained JOB, frozen macro pair and same-attempt native logs."""
    import runpy
    repo = Path(__file__).resolve().parents[2]
    stem = context['stem']
    roles = launcher_roles()
    output = admitted_output(output, roles)
    found = inventory(output, stem)
    require(all(stem+s in found for s in NATIVE_SUFFIXES + ('_recon.root',)), 'missing retained native products')
    helper = runpy.run_path(str(repo / 'background_samples/prepare_ksigma0.py'))
    manifest = helper['load_manifest']()
    macro = root / 'recon_hcana/recon_hcana.C'
    raw = macro.read_bytes()
    original = raw.replace(helper['FILE_OWNED_DESTRUCTOR'], helper['ARCHIVED_DESTRUCTOR'], 1)
    require(helper['reconstruction_macro'](original, manifest['common_sources']['recon_hcana.C']['archive_sha256']) == raw,
            'unreviewed retained reconstruction macro')
    header = root / 'recon_hcana/recon_hcana.h'
    require(file_hash(header) == manifest['common_sources']['recon_hcana.h']['archive_sha256'], 'unreviewed retained reconstruction header')
    logs = attempt_logs(root, stem, roles)
    require(re.findall(r'^\s*filename=\s*(\S+)', (logs/'generator.log').read_text(), re.M) == ['input/'+stem+'.inp'],
            'generator log does not bind the retained setting')
    require(stem+'.bin' in (logs/'converter.log').read_text(), 'converter log does not bind the retained setting')
    require(report((logs/'root-probe.log').read_text()) == context['root_runtime']['pyroot'], 'retained log ROOT identity mismatch')
    for status in logs.glob('*.status'):
        if status.stem != 'validation': require(status.read_text().strip() == '0', 'failed retained stage: '+status.stem)
    # Only previously retained evidence binds historical bytes. A digest first
    # calculated by this validator is a preservation snapshot, not provenance.
    identity_log = logs/'product-identity.log'
    if identity_log.is_file() and identity_log.stat().st_size:
        evidence = report(identity_log.read_text())
        require((logs/'product-identity.status').read_text().strip() == '0', 'failed producer identity stage')
        require(context.get('producer_products') == evidence, 'producer metadata/log identity mismatch')
        require(Path(evidence['output']).resolve() == output, 'producer output destination mismatch')
        require(Path(evidence['job']).resolve() == root.resolve(), 'producer JOB identity mismatch')
    else:
        identity_log = logs/'validation.log'
        text = identity_log.read_text() if identity_log.is_file() else ''
        if not re.search(r'^KSIGMA0_VALIDATOR=', text, re.M):
            raise ValueError('BLOCKED: no contemporaneous product-to-JOB byte identity for '+str(root)+
                '; need already-retained original producer/validation checksum evidence or original per-attempt '+
                'raw ROOT, reconstructed ROOT and .hist/.gen/.geni copies linked to this JOB; '+
                'do not create retroactive provenance or regenerate events. Products: '+', '.join(str(output/n) for n in found))
        evidence = report(text)
        historical = {str(Path(p).resolve()): sha for p,sha in evidence.get('retained_attempt_sources_sha256', {}).items()}
        bound_paths = [output/n for n in found] + [root/'runtime.json', macro, header]
        bound_paths += [logs/(stage+'.log') for stage in ('generator','converter','reconstruction','root-probe')]
        require(all(historical.get(str(p.resolve())) == file_hash(p) for p in bound_paths),
                'BLOCKED: missing/mismatched contemporaneous JOB/product bindings; need original retained evidence for '+str(root))
    native_names = {stem+x for x in PRODUCT_SUFFIXES if x != '_consumer.root'}
    expected = {n:sha for n,sha in evidence.get('products', {}).items() if n in native_names}
    actual = {n:sha for n,sha in found.items() if n in native_names}
    require(evidence.get('stem') == stem and expected == actual,
            'retained products differ from contemporaneous attempt evidence')
    paths = [output/name for name in found] + [root/'runtime.json', macro, header]
    paths += [p for p in logs.iterdir() if p.is_file() and not p.name.startswith('validation.')]
    if identity_log not in paths: paths.append(identity_log)
    require(all(p.is_file() and not p.is_symlink() for p in paths), 'invalid retained source file')
    return {str(p.resolve()): file_hash(p) for p in paths}


def rollback_publications(owned):
    """Never unlink a pre-existing or subsequently replaced inode."""
    while owned:
        final, device, inode = owned[-1]
        try: stat = final.lstat()
        except FileNotFoundError:
            owned.pop()
            continue
        if (stat.st_dev, stat.st_ino) == (device, inode): final.unlink()
        owned.pop()


def publish_validation(root, staged_consumer, final_consumer, result, owned=None):
    """Publish a complete pair; undo only our own inodes on handled failure."""
    owned = [] if owned is None else owned
    receipt = root/'validation.json'
    require(not final_consumer.exists() and not final_consumer.is_symlink(), 'existing consumer preserved')
    require(not receipt.exists() and not receipt.is_symlink(), 'existing validation record preserved')
    payload = (json.dumps(result, sort_keys=True, allow_nan=False)+'\n').encode()
    previous_sigterm = signal.getsignal(signal.SIGTERM)
    terminating = False
    def terminate(signum, frame):
        nonlocal terminating
        if not terminating:
            terminating = True
            # SystemExit unwinds both publisher and CLI-owned rollback/finally.
            # Repeated SIGTERM during that unwind must not interrupt cleanup.
            raise SystemExit(128 + signum)
    try:
        signal.signal(signal.SIGTERM, terminate)
        with tempfile.TemporaryDirectory(prefix='.sigma-receipt-', dir=root) as temporary:
            staged_receipt = Path(temporary)/'validation.json'
            with staged_receipt.open('x', encoding='utf-8', newline='\n') as record:
                record.write(payload.decode())
                record.flush()
                os.fsync(record.fileno())
            require(staged_receipt.read_bytes() == payload, 'staged validation record mismatch')
            for staged, final in ((staged_consumer, final_consumer), (staged_receipt, receipt)):
                stat = staged.stat()
                owned.append((final, stat.st_dev, stat.st_ino))
                try:
                    os.link(staged, final)
                except FileExistsError:
                    owned.pop()  # EEXIST grants no ownership, even for identical bytes
                    raise
    except BaseException:
        rollback_publications(owned)
        raise
    finally:
        signal.signal(signal.SIGTERM, previous_sigterm)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest='mode', required=True)
    modes.add_parser('probe')
    producer = modes.add_parser('producer-products', help='current producer only; never historical recovery')
    producer.add_argument('root', type=Path)
    producer.add_argument('output', type=Path)
    validate = modes.add_parser('validate')
    validate.add_argument('root', type=Path)
    validate.add_argument('--output', type=Path)
    validate.add_argument('--analysis-json', type=Path, help='existing ordinary same-epsilon analysis JSON for selection parity')
    active = modes.add_parser('runtime')
    active.add_argument('probe', type=Path)
    active.add_argument('root', type=Path)
    active.add_argument('stem')
    active.add_argument('prefix', type=Path)
    linked = modes.add_parser('loader')
    linked.add_argument('root', type=Path)
    linked.add_argument('log', type=Path)
    args = parser.parse_args()
    if args.mode == 'probe':
        import ROOT
        result = root_identity(ROOT)
    elif args.mode == 'producer-products':
        result = producer_products(args.root, args.output)
    elif args.mode == 'runtime':
        result = runtime(args.probe, args.root, args.stem, args.prefix)
    elif args.mode == 'loader':
        result = loader(args.root, args.log)
    else:
        require(not (args.root / 'validation.json').exists() and not (args.root / 'validation.json').is_symlink(), 'existing validation record preserved')
        args.root = args.root.resolve(strict=True)
        context = json.loads((args.root / 'runtime.json').read_text())
        output = (args.output or args.root / 'OUTPUTS').resolve(strict=True)
        args.output = output
        originals = attempt_sources(args.root, output, context)
        def preserve_originals():
            require(all(file_hash(Path(p)) == sha for p,sha in originals.items()), 'retained source changed during validation')
        published = []
        def publish(staged, final, result):
            result['retained_attempt_sources_sha256'] = originals
            result['products'] = inventory(output, context['stem'])
            result['products'][final.name] = file_hash(staged)
            result['reconstruction_sources'] = {name: file_hash(args.root/'recon_hcana'/name)
                                               for name in ('recon_hcana.C','recon_hcana.h')}
            preserve_originals()
            publish_validation(args.root, staged, final, result, published)
        try:
            result = validate_attempt(args.root, context, args.output, args.analysis_json, preserve_originals, publish)
            print('KSIGMA0_VALIDATOR=' + json.dumps(result, sort_keys=True, allow_nan=False))
        except BaseException:
            rollback_publications(published)
            raise
        return
    print('KSIGMA0_VALIDATOR=' + json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == '__main__':
    main()
