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


HISTORICAL_JOBS = {'sigma0-job.dHFdP0': 'Prod_Coin_Q4p4W2p74right_highe',
                   'sigma0-job.NF1Jr3': 'Prod_Coin_Q4p4W2p74left_highe',
                   'sigma0-job.Bmtp3R': 'Prod_Coin_Q4p4W2p74center_highe'}
# NtupleInit.f, no target field, doing_kaon: the converter's ordered schema.
SIGMA_TAGS = tuple(('hsdelta hsyptar hsxptar hsytar hsxfp hsxpfp hsyfp hsypfp '
    'hsdeltai hsyptari hsxptari hsytari ssdelta ssyptar ssxptar ssytar ssxfp ssxpfp ssyfp ssypfp '
    'ssdeltai ssyptari ssxptari ssytari q nu Q2 W epsilon Em Pm thetapq phipq missmass mmnuc phad t '
    'pmpar pmper pmoop fry radphot pfermi siglab sigcm Weight decdist Mhadron pdotqhat Q2i Wi ti '
    'phicm thetacm epscm saghai factor').split())


def binary_raw_identity(binary, tree, ncontribute):
    """Pinned gfortran sequential ABI; bounded streaming, no converter execution.

    Pinned Makefiles use integer*4, real*8, real*4 and no record-marker override.
    Detect both byte orders/marker widths from framing, but support only the
    pinned four-byte marker ABI. Never accept the converter's partial-EOF or
    ten-million-event truncation behavior as complete equality.
    """
    with binary.open('rb', buffering=1024*1024) as stream:
        prefix = stream.read(24)
        candidates = []
        for endian in ('<', '>'):
            for width, code in ((4, 'i'), (8, 'q')):
                if len(prefix) < 2*width+4: continue
                lead = struct.unpack(endian+code, prefix[:width])[0]
                count = struct.unpack(endian+'i', prefix[width:width+4])[0]
                tail = struct.unpack(endian+code, prefix[width+4:2*width+4])[0]
                if lead == tail == 4 and 1 <= count <= 80: candidates.append((endian, width, count))
        require(len(candidates) == 1, 'ambiguous/unsupported native record framing')
        endian, width, fields = candidates[0]
        require(width == 4, 'unsupported native record marker width; pinned ABI requires 4')
        stream.seek(0)
        def record(size, eof=False):
            offset = stream.tell()
            marker = stream.read(4)
            if not marker and eof: return None
            require(len(marker) == 4, 'truncated native record marker at byte '+str(offset))
            require(struct.unpack(endian+'i', marker)[0] == size,
                    'native record length mismatch at byte '+str(offset))
            payload, tail = stream.read(size), stream.read(4)
            require(len(payload) == size and len(tail) == 4 and tail == marker,
                    'truncated/mismatched native record at byte '+str(offset))
            return payload
        require(struct.unpack(endian+'i', record(4))[0] == fields, 'native header changed')
        names = []
        for _ in range(fields):
            tag = record(16)
            # froot.c truestr stops at the FIRST blank or NUL, not rstrip.
            name = re.split(b'[ \x00]', tag, maxsplit=1)[0]
            require(re.fullmatch(rb'[A-Za-z_][A-Za-z_0-9]{0,15}', name) and
                    all(c in (0, 32) for c in tag[len(name):]), 'invalid native tag')
            names.append(name.decode('ascii'))
        require(len(set(names)) == fields and tuple(names) == SIGMA_TAGS, 'native tag inventory/order mismatch')
        require(branch_names(tree) == names, 'binary/raw branch inventory/order mismatch')
        scalar_types(tree, names)
        require(all(tree.GetLeaf(n).GetTypeName() == 'Float_t' for n in names), 'binary/raw branch type mismatch')
        entries = tree.GetEntries()
        require(0 < entries == ncontribute <= 10000000, 'binary/raw/Ncontribute count or converter limit mismatch')
        for event in range(entries):
            require(tree.GetEntry(event) > 0, 'unreadable raw entry '+str(event))
            for field, name in enumerate(names):
                payload = record(8)
                value = struct.unpack(endian+'d', payload)[0]
                actual = float(getattr(tree, name))
                require(math.isfinite(value) and math.isfinite(actual),
                        'nonfinite binary/raw value at event %d field %d (%s)' % (event, field, name))
                try: converted = struct.pack('<f', value)
                except OverflowError: raise ValueError('float32 overflow at event %d field %s' % (event, name))
                require(math.isfinite(struct.unpack('<f', converted)[0]) and converted == struct.pack('<f', actual),
                        'binary/raw value mismatch at event %d field %d (%s)' % (event, field, name))
        require(record(8, eof=True) is None, 'uncompared native tail/extra event')
        return dict(entries=entries, fields=fields, byte_order='little' if endian == '<' else 'big',
                    record_marker_bytes=width, all_float32_bits_equal=True, clean_event_EOF=True)


def historical_sources(root, output, context, confirmations):
    """Explicit three-JOB admission; never a fallback from strict evidence."""
    import runpy
    root = root.resolve(strict=True)
    stem = context['stem']
    require(HISTORICAL_JOBS.get(root.name) == stem, 'unauthorized historical JOB/stem')
    roles = launcher_roles()
    output = admitted_output(output, roles)
    require(root.parent == Path(roles['KSIGMA0_BASE']).resolve(strict=True), 'historical JOB outside configured Sigma installation')
    logs = attempt_logs(root, stem, roles)
    require('producer_products' not in context and not any(os.path.lexists(logs/n) for n in
            ('product-identity.log', 'product-identity.status', 'validation.status', 'validation.log')),
            'strict evidence present; historical admission cannot bypass failed/malformed strict evidence')
    found = inventory(output, stem)
    require(all(stem+s in found for s in NATIVE_SUFFIXES+('_recon.root',)), 'missing historical products')
    require(stem+'_consumer.root' not in found, 'existing consumer preserved')
    repo = Path(__file__).resolve().parents[2]
    helper = runpy.run_path(str(repo/'background_samples/prepare_ksigma0.py'))
    manifest = helper['load_manifest']()
    setting = next(s for s in manifest['settings'] if s['canonical_stem'] == stem)
    macro, header = [root/'recon_hcana'/n for n in ('recon_hcana.C', 'recon_hcana.h')]
    inp = root.parent/'input'/(stem+'.inp')
    binary = root/'worksim'/(stem+'.bin')
    pin = root.parent/'.kaonlt-sigma0.json'
    paths = [root/'started', root/'runtime.json', binary, inp, macro, header, pin]
    paths += [output/n for n in found]
    paths += [logs/(n+'.log') for n in ('generator','converter','reconstruction','root-probe','root-config','converter-loader',
                                      'generator-build','converter-build')]
    paths += [p for p in logs.iterdir() if p.is_file() and not p.name.startswith('validation.') and p not in paths]
    require(all(p.is_file() and not p.is_symlink() and (p == root/'started' or p.stat().st_size > 0) for p in paths),
            'invalid historical source file')
    require(not (root/'worksim').is_symlink(), 'historical binary must use original JOB-local worksim')
    hashes = {str(p.resolve()): file_hash(p) for p in paths}
    require(json.loads(pin.read_text()).get('commit') == helper['REFERENCE_COMMIT'], 'historical SIMC source pin mismatch')
    require(json.loads((root/'runtime.json').read_text()) == context, 'historical runtime context changed')
    raw = macro.read_bytes()
    original = raw.replace(helper['FILE_OWNED_DESTRUCTOR'], helper['ARCHIVED_DESTRUCTOR'], 1)
    require(helper['reconstruction_macro'](original, manifest['common_sources']['recon_hcana.C']['archive_sha256']) == raw,
            'unreviewed historical reconstruction macro')
    require(file_hash(header) == manifest['common_sources']['recon_hcana.h']['archive_sha256'], 'unreviewed historical header')
    require(file_hash(inp) == setting['input_sha256'], 'historical original input mismatch')
    require(re.findall(r'^\s*filename=\s*(\S+)', (logs/'generator.log').read_text(), re.M) == ['input/'+stem+'.inp'],
            'historical generator/input mismatch')
    require(re.findall(r'opening file:\s*(\S+)', (logs/'converter.log').read_text()) == ['../../worksim/'+stem+'.bin'],
            'historical converter/input mismatch')
    require(report((logs/'root-probe.log').read_text()) == context['root_runtime']['pyroot'] and
            context['root_runtime']['pyroot']['version_int'] == 62408, 'historical ROOT identity mismatch')
    require((logs/'root-config.log').read_text().strip() and
            Path(context['root_runtime']['pyroot']['core']).resolve().is_relative_to(
                Path((logs/'root-config.log').read_text().strip()).resolve()), 'historical ROOT prefix mismatch')
    loader(root, logs/'converter-loader.log')
    for status in logs.glob('*.status'):
        require(status.read_text().strip() == '0', 'failed historical stage: '+status.stem)
    for name in ('generator-build','converter-build'):
        text = (logs/(name+'.log')).read_text()
        require('gfortran' in text and not re.search(r'-f(?:record-marker|convert|default-integer|default-real|real-8-real-16)',
                text.replace('-fdefault-real-8','') if name == 'generator-build' else text), 'unsupported/unestablished historical Fortran build ABI')
    require(all(file_hash(Path(p)) == sha for p,sha in hashes.items()), 'historical source changed during admission')
    confirmed = {str(p.resolve(strict=True)) for p in confirmations}
    require(confirmed <= hashes.keys(), 'custody confirmation outside this original per-JOB set')
    missing = sorted(hashes.keys() - confirmed)
    return hashes, dict(basis='bounded_historical_three_high', job=str(root), stem=stem,
        present_day_hashes_only=True, historical_product_checksums='not captured; unknown',
        historical_ROOT_container_bytes='unknown', custody_confirmed_paths=sorted(confirmed),
        missing_custody_paths=missing, normalized_admission='BLOCKED' if missing else 'eligible',
        association='explicit user confirmation of original same-run files; not historical hash proof')


def historical_metadata(hist_text, input_text):
    """Frozen grabHistData: stod beam; num_split float vectors, first labels."""
    def pair(label):
        numeric = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][-+]?\d+)?'
        matches = re.findall(r'^\s*'+re.escape(label)+r'\s*=\s*('+numeric+r')\s+('+numeric+r')', hist_text, re.M)
        require(len(matches) == 1, 'missing/ambiguous historical hist '+label)
        return [f32(float(x.replace('D','e'))) for x in matches[0]]
    m = dict(Ein=number(hist_text, r'\bEbeam'))
    for label, keys in [('momentum', ('kf0','Pf0')), ('angle', ('e_th','h_th')),
                        ('xptar offset', ('spec_e_xptar_offset','spec_p_xptar_offset')),
                        ('yptar offset', ('spec_e_yptar_offset','spec_p_yptar_offset'))]:
        m.update(zip(keys, pair(label)))
    # SIMC reads central values into REAL*4 and prints four decimals in .hist.
    associations = {'Ein':'Ebeam','kf0':'spec%e%P','Pf0':'spec%p%P','e_th':'spec%e%theta','h_th':'spec%p%theta',
                    'spec_e_xptar_offset':'spec%e%offset%xptar','spec_p_xptar_offset':'spec%p%offset%xptar',
                    'spec_e_yptar_offset':'spec%e%offset%yptar','spec_p_yptar_offset':'spec%p%offset%yptar'}
    for key, label in associations.items():
        value = number(input_text, r'(?m)^\s*'+re.escape(label))
        if key in ('spec_e_xptar_offset','spec_p_xptar_offset',
                   'spec_e_yptar_offset','spec_p_yptar_offset'):
            value /= 1000.  # Pinned dbase.f converts these four inputs before reporting.
        require(abs(m[key]-f32(value)) <= max(0.000051, math.ulp(f32(value))), 'historical hist/input setting mismatch: '+label)
    m['e_th'] = -m['e_th']
    return m


def historical_derived(ROOT, before, metadata):
    """Read-only evaluation of frozen kaon formulas, using admitted ROOT vectors.

    No macro loading, reconstruction invocation or file writes. Float buffers
    and num_split rounding match the frozen C++ source, including signed M().
    """
    def transport(p, xp, yp, theta):
        th = math.pi/180. * theta
        ct = math.cos(th)
        ts = math.acos(ct)
        tmp = math.sqrt(1.-ct*ct)
        ps = 0. if abs(tmp) < 1e-6 else math.acos(math.sqrt(1.-ct*ct)/tmp)
        if th/(2*math.pi)-math.floor(th/(2*math.pi)) > .5: ps = math.pi-ps
        st, ct, sp, cp = math.sin(ts), math.cos(ts), math.sin(ps), math.cos(ps)
        norm = math.sqrt(ct*ct+st*st*cp*cp)
        rotation = ROOT.TRotation()
        rotation.SetToIdentity().RotateAxes(ROOT.TVector3(st*st*sp*cp/norm,-norm,st*ct*sp/norm),
            ROOT.TVector3(ct/norm,0.,-st*cp/norm), ROOT.TVector3(st*cp,st*sp,ct))
        v = ROOT.TVector3(xp,yp,1.)
        v *= p/math.sqrt(1.+xp*xp+yp*yp)
        return rotation*v
    m = metadata
    ein, kf0, pf0 = [m[n]/1000. for n in ('Ein','kf0','Pf0')]
    kf, pf = kf0*(1.+f32(before['hsdelta']/100)), pf0*(1.+f32(before['ssdelta']/100))
    e = transport(kf, before['hsxptar']+m['spec_e_xptar_offset']/1000.,
                  before['hsyptar']+m['spec_e_yptar_offset']/1000., m['e_th'])
    p = transport(pf, before['ssxptar']+m['spec_p_xptar_offset']/1000.,
                  before['ssyptar']+m['spec_p_yptar_offset']/1000., m['h_th'])
    initial = ROOT.TLorentzVector(0.,0.,math.sqrt(ein*ein-.00051099**2),ein)
    final = ROOT.TLorentzVector(e.X(),e.Y(),e.Z(),math.sqrt(kf*kf+.00051099**2))
    target = ROOT.TLorentzVector(0.,0.,0.,.938272)
    q = initial-final
    x = ROOT.TLorentzVector(); x.SetVectM(p,.493677)
    b = target+q-x
    rotation = ROOT.TRotation(); rotation.SetZAxis(q.Vect(),final.Vect()).Invert()
    xq, bq = x.Vect(), b.Vect()
    xq *= rotation; bq *= rotation
    em = f32(f32(q.E())+target.M()-x.E())
    missing = ROOT.TLorentzVector(-bq.X(),-bq.Y(),-bq.Z(),em)
    qmag, q2 = f32(q.P()), f32(-q.M2())
    w2 = (target+q).M2()
    values = dict(q=qmag,Q2=q2,W=math.sqrt(w2) if w2 > 0 else before['W'],nu=q.E(),Em=em,Pm=bq.Mag(),
        epsilon=1./(1.+2.*qmag*qmag/q2*math.tan(initial.Angle(final.Vect())/2.)**2),
        thetapq=xq.Theta(),phipq=xq.Phi(),t=(q-x).M2(),missmass=missing.M(),s=(q+target).M2(),u=(q-b).M2())
    for detector, z in (('paero',231.),('phgcer',156.27),('pend',300.)):
        values[detector+'_z_det'] = z
        for axis, pos, slope in (('x','ssxfp','ssxpfp'),('y','ssyfp','ssypfp')):
            values[detector+'_'+axis+'_det'] = detector_axis(before[pos],before[slope],z)
    return {n:f32(v) for n,v in values.items()}


def historical_content(root, output, context):
    import ROOT
    require(root_identity(ROOT) == context['root_runtime']['pyroot'], 'historical validator ROOT identity mismatch')
    stem = context['stem']
    hist_text = (output/(stem+'.hist')).read_text()
    hist = parse_hist(hist_text)
    m = historical_metadata(hist_text, (root.parent/'input'/(stem+'.inp')).read_text())
    log = attempt_logs(root, stem, launcher_roles())
    reconstruction = (log/'reconstruction.log').read_text()
    for key, value in dict(m, Ngen=hist['Ngen_requested'], normfac=hist['normfac']).items():
        matches = re.findall(r'^'+re.escape(key)+r':\s*([-+0-9.eE]+)', reconstruction, re.M)
        require(len(matches) == 1 and float(matches[0]) == float(format(value,'.6g')),
                'historical reconstruction metadata mismatch: '+key)
    ntried = number(hist_text,r'\bNtried')
    require(ntried == int(ntried) and ntried >= hist['Ncontribute'], 'historical trial count mismatch')
    generator = (log/'generator.log').read_text()
    last = re.findall(r'---> Last Event\s+(\d+)\s+\.\.\.\s+(\d+)\s+successes', generator)
    require(len(last) == 1 and tuple(map(int,last[0])) == (int(ntried),hist['Ncontribute']),
            'historical generator/sidecar counts mismatch')
    gen, geni = [(output/(stem+s)).read_text() for s in ('.gen','.geni')]
    require('HMS Trials:' in geni and 'SHMS Trials:' in geni, 'missing historical transport counters')
    trials = [int(x) for x in re.findall(r'(?:HMS|SHMS) Trials:\s*(\d+)',geni)]
    require(len(trials) == 2 and all(hist['Ncontribute'] <= n <= ntried for n in trials),
            'historical transport/trial count mismatch')
    # A printed count histogram may lose flow and round bins; do not equate its
    # integral to all accepted rows. Original E delta deliberately duplicates
    # contributing E delta in pinned simc.f, and can be checked exactly.
    def section(label):
        match = re.search(re.escape(label)+r'\s*\n[^\n]*\n((?:[ \t]*[-+0-9.][^\n]*\n)+)',gen)
        require(match, 'missing historical .gen section: '+label)
        result = [[float(x.replace('D','e')) for x in line.split()] for line in match[1].splitlines()]
        require(result and all(len(r)==6 and all(math.isfinite(v) for v in r) for r in result), 'invalid .gen numeric section')
        return result
    contrib = section('Distributions of Contributing E arm Events:')
    original = section('Original E arm Events:')
    require([(r[0],r[1]) for r in contrib] == [(r[0],r[1]) for r in original], 'historical .gen overlapping distribution mismatch')
    section('Distributions of Contributing P arm Events:')
    raw_file, raw = open_tree(ROOT, output/(stem+'.root'))
    recon_file = None
    try:
        binary = binary_raw_identity(root/'worksim'/(stem+'.bin'),raw,hist['Ncontribute'])
        recon_file, recon = open_tree(ROOT,output/(stem+'_recon.root'))
        names = branch_names(recon)
        scalar_types(recon,names)
        require(all(recon.GetLeaf(n).GetTypeName() == 'Float_t' for n in names), 'historical reconstructed scalar type mismatch')
        survivors = iter(rows(recon,names)); count = 0
        for i,before in enumerate(rows(raw,SIGMA_TAGS)):
            if not tray(before,stem): continue
            expected = dict(before, **historical_derived(ROOT,before,m))
            require(set(names) == set(expected), 'historical reconstructed branch inventory mismatch')
            after = next(survivors,None)
            require(after is not None, 'historical derived surviving count mismatch')
            for name in names:
                require(struct.pack('<f',after[name]) == struct.pack('<f',expected[name]),
                        'historical derived mismatch at raw event %d branch %s; need original reconstruction binding or convention evidence' % (i,name))
            count += 1
        require(count and next(survivors,None) is None, 'historical derived count mismatch')
        return dict(binary_raw=binary, reconstructed=dict(entries=count,all_float32_bits_equal=True),
                    normalization_consistency=dict(histogram=hist, generator_counts=True, overlapping_gen_distribution=True,
                                                   transport_counters=trials, same_run_lineage='requires explicit original-file custody'))
    finally:
        if recon_file: recon_file.Close()
        raw_file.Close()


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
    validate.add_argument('--historical-retained', action='store_true',
                          help='explicit bounded evidence basis for the three authorized original high-epsilon JOBs only')
    validate.add_argument('--confirm-original', type=Path, action='append', default=[], metavar='FILE',
                          help='with --historical-retained: attest original same-run custody of this specific retained file; repeat for each named source, including normalization sidecars')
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
        require(args.historical_retained or not args.confirm_original, 'custody confirmation requires explicit historical choice')
        historical = None
        if args.historical_retained:
            originals, historical = historical_sources(args.root, output, context, args.confirm_original)
        else:
            originals = attempt_sources(args.root, output, context)
        def preserve_originals():
            require(all(file_hash(Path(p)) == sha for p,sha in originals.items()), 'retained source changed during validation')
        published = []
        def publish(staged, final, result):
            if historical is not None: result['admission_evidence'] = historical
            result['retained_attempt_sources_sha256'] = originals
            result['products'] = inventory(output, context['stem'])
            result['products'][final.name] = file_hash(staged)
            result['reconstruction_sources'] = {name: file_hash(args.root/'recon_hcana'/name)
                                               for name in ('recon_hcana.C','recon_hcana.h')}
            preserve_originals()
            publish_validation(args.root, staged, final, result, published)
        try:
            if historical is not None:
                historical['content_checks'] = historical_content(args.root, output, context)
                preserve_originals()
                if historical['missing_custody_paths']:
                    print('KSIGMA0_VALIDATOR=' + json.dumps(dict(stem=context['stem'], status='BLOCKED',
                        detached_event_integrity=True, admission_evidence=historical,
                        scientific_acceptance=False, consumer_binding_exported=False), sort_keys=True, allow_nan=False))
                    raise ValueError('BLOCKED: original per-JOB sidecar/file custody unresolved; confirm only genuinely original files named in missing_custody_paths')
                historical['normalized_admission'] = 'admitted bounded historical basis'
            result = validate_attempt(args.root, context, args.output, args.analysis_json, preserve_originals, publish)
            print('KSIGMA0_VALIDATOR=' + json.dumps(result, sort_keys=True, allow_nan=False))
        except BaseException:
            rollback_publications(published)
            raise
        return
    print('KSIGMA0_VALIDATOR=' + json.dumps(result, sort_keys=True, allow_nan=False))


if __name__ == '__main__':
    main()
