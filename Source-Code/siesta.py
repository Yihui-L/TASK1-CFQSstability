"""Render the independent CFQS SIESTA cases from their published diagnostics.

Reference scans have a bNN subdirectory. Each optimized equilibrium has a
separate section within its case. The fixed-pressure scan uses the DESC xNNNN keys.
Only traces of the final field belong here. The INIT checkpoint is used for
the solver history and quantitative pressure, current and field comparisons.
"""
import csv
import re
from fractions import Fraction
from hashlib import sha256
from html import escape
from math import hypot, isclose


PAGES = [('', '输入与计算'), ('balance', '力平衡'), ('profiles', '剖面与截面'),
         ('topology', '庞加莱图与周期轨道'), ('checks', '数值验证'), ('files', '数据与输入')]
STAGES = [('INIT', 'initial', 'initial'), ('RES', 'resist', 'resist'), ('FINAL', 'ideal', 'final')]
OPTIMIZED = {
    'M1': ('LA9','67eab3fe79c020f2dda312b228d00f89a32631401bf5dc05046c492a77d8de2b'),
    'M2': ('LB5','051f87f617f7800f944d9b375a62e467fd74aef634f8feaba5404d16e87dd234'),
}
RECHECK = ('1/2','8/15','6/11','4/7')
FULL_SCAN = ('2/5','3/7','4/9','1/2','8/15','6/11','4/7')


class ReferenceScan:
    """Keep each sequence of SIESTA points bound to its own DESC tables and links."""
    currents = None

    def __init__(self, site, root, desc, tables, labels, methods=None):
        self.root, self.desc = root, desc
        self.case = root.split('/')[0]
        self.parameters, self.coils, self.scan = tables
        self.methods = methods or {}
        assert all(path.startswith(self.case+'/') for path in (desc, *self.methods, *self.methods.values()))
        keys = {f'b{2*i:02d}': beta for i, beta in enumerate(labels, 1)}
        found = {p.parent.parent.name for p in (site/root).glob('b*/data/reference.json')}
        assert found and found <= keys.keys(), ('Unknown or missing SIESTA cases', root, found)
        self.points = {key: label for key, label in keys.items() if key in found}
        self.label = (f'{labels[0]} 至 {labels[-1]} 的七个工作点' if len(self.points)==len(labels)
                      else '、'.join(self.points.values()))


def case4_screened_ratios(ref, base):
    """Preserve the per-point scan, including ratios with no accepted root."""
    labels = ref.get('screened_ratios')
    if not isinstance(labels, list):
        raise ValueError((base, 'Missing or invalid screened_ratios'))
    for r in labels:
        if not isinstance(r, str) or not re.fullmatch(r'[1-9][0-9]*/[1-9][0-9]*', r) or str(Fraction(r)) != r:
            raise ValueError((base, 'Expected a positive reduced fraction', r))
    if len(set(labels)) != len(labels):
        raise ValueError((base, 'Duplicate screened_ratios'))
    return tuple(labels)


def residue_files(path):
    """Return exact winding ratios and filenames in order of increasing |ι|."""
    found = []
    for file in path.glob('residues_*.csv'):
        match = re.fullmatch(r'residues_(\d+)_(\d+)\.csv', file.name)
        assert match, ('Unexpected residue filename', file)
        found.append((Fraction(int(match[1]), int(match[2])), file.name))
    return sorted(found)


def sci(x, precision=3):
    if x is None:
        return '—'
    if x == 0:
        return '0'
    a, b = f'{x:.{precision}e}'.split('e')
    power = str(int(b)).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return a.replace('-', '−') + ' × 10' + power


def pct(f):
    return f'{100*f:.4g}%'


def common_roots(check):
    """Same initial crossing rematched by both radial interpolation schemes."""
    return [x for x in check['rows'] if x['native'] is not None and x['alternate'] is not None]


def change(start, end):
    if end == start:
        return '不变'
    return ('降低' if end < start else '增加') + f' {abs(1-end/start):.2%}'


def namelist(path):
    # The released JCF files contain one assignment per line.
    rows = (line.split('!', 1)[0].strip() for line in path.read_text().splitlines())
    return {k.strip().upper(): v.strip().rstrip(',').strip("'\"")
            for line in rows if '=' in line for k,v in [line.split('=', 1)]}


def check_vessel(path, meta):
    """Compare the two Fourier tables after changing mode order and scale."""
    source = (path/'vacuum_vessel.txt').read_bytes()
    lf = source.replace(b'\r\n',b'\n')
    assert meta['source_sha256'] in {sha256(raw).hexdigest() for raw in (source,lf,lf.replace(b'\n',b'\r\n'))}
    def coefficients(name, swapped):
        modes={}
        for line in (path/name).read_text().splitlines():
            if not line.strip() or line.lstrip()[0] in '!#':
                continue
            i,j,r,z = line.split()
            key = (int(j),int(i)) if swapped else (int(i),int(j))
            assert key not in modes, (name,key)
            modes[key]=(float(r),float(z))
        return modes
    original = coefficients('vacuum_vessel.txt',False)
    actual = coefficients('vessel_full.dat',True)
    assert len(original) == 61 and original.keys()==actual.keys()
    for (m,n),(r,z) in original.items():
        factor = .98 if m > 0 else 1.
        assert all(isclose(v,factor*u,rel_tol=1e-8,abs_tol=1e-13)
                   for u,v in zip((r,z),actual[m,n])), ('Vessel coefficient mismatch',m,n)
    return tuple(sorted(actual.items()))


def numerical_settings(path):
    """Parse the two changed Fortran constants in this case's unified diff."""
    values = {'-':{}, '+':{}}
    for line in (path/'numerics.patch').read_text().splitlines():
        if not line or line[0] not in values:
            continue
        content = line[1:].split('!',1)[0]
        pair = re.search(r'\b(fac|ftol)\s*=\s*([.0-9]+(?:[de][+-]?[0-9]+)?)', content, re.I)
        if pair:
            values[line[0]][pair[1].lower()] = float(pair[2].lower().replace('d','e'))
    old, new = values['-'], values['+']
    assert old['fac'] == .5 and 0 < new['fac'] < old['fac']
    assert old['ftol'] == 1e-20 and 0 < new['ftol'] < old['ftol']
    return old,new


def case4_middle(g, series):
    """Show only symmetric crossings rematched inside the same radial band."""
    rows, retention = [], []
    for key, label in series.points.items():
        base = series.root+'/'+key
        path = base+'/data/'
        ratios = case4_screened_ratios(g.read(path+'reference.json'), base)
        roots = g.read(path+'normal_checks.json')
        checks = g.read(path+'orbit_checks.json')
        base_run = g.read(path+'final_tracing.json')['traces']['all']
        step = g.read(path+'step_1024.json')
        fine = g.read(path+'step_2048.json')
        n = base_run['survive']
        n2 = n + sum((x['code1024']==0)-(x['code512']==0) for x in step['changes'])
        n3 = n2 + sum((x['code2048']==0)-(x['code1024']==0) for x in fine['changes'])
        assert n3==fine['complete_count_2048'] and base_run['seeds']==309
        sheet = g.read(path+'summary.json')['reference']['DESC_surface_Krms_Am']/1000
        retention.append([g.link(base+'/checks',label,'#tracking'),f'{sheet:.3f}',n,n2,n3,
                          len(step['changes']),len(fine['changes'])])
        selected, both, single = [], [], []
        for ratio in ratios:
            if any(.2<=rho<=.9 for rho in roots['roots_'+ratio.replace('/','_')]):
                selected.append(ratio)
            points = common_roots(checks.get(ratio, {'rows':[]}))
            kinds = {pt['kind'] for pt in points
                     if all(.2<=p['rho']<=.9 for p in (pt,pt['native'],pt['alternate']))}
            if kinds=={'O','X'}:
                both.append(ratio)
            elif kinds:
                single.append(ratio+'（'+next(iter(kinds))+'）')
        rows.append([g.link(base+'/topology',label,'#islands'),*('、'.join(r) or '—' for r in (selected,both,single))])
    return (g.h('retention','面电流与追踪完整性')
            +g.para('K 为 DESC 面电流密度在参考 LCFS 上的面积加权均方根。每点在参考网格上布置 309 个起点，'
                    '按每场周期 512、1024、2048 步追踪，列出追满 512 个场周期的轨迹数。末两列统计相邻步长间终止分类改变的轨迹数。')
            +g.grid(['⟨β⟩','K (kA/m)','512 步','1024 步','2048 步','512 → 1024','1024 → 2048'],retention,'步长加密与追踪状态',True)
            +g.para('追踪完整性受插值范围、起点与终态场影响。追满率不能直接换算成磁面覆盖率或粒子约束率。')
            +g.h('periods','中径有理面与终态周期点')
            +g.para('范围为 0.2 ≤ ρ ≤ 0.9。输入列按导出 WOUT 的 |ι| 在 s = ρ² 上作三次样条插值。'
                    '终态列要求每场周期 512 步的对称截点在 1024 步下用两种径向插值都能找到同型根，且三次位置都在上述范围内。'
                    '此表仅比较统一筛查的 14 组绕转数。点击比压可查看截点位置、Greene 留数、独立积分误差与 DESC 有理面补查。')
            +g.grid(['⟨β⟩','输入有理面 |ι|','终态同时检出 O 和 X','终态只检出一型'],rows,'中径范围内的交点与周期点',True)
            +g.para('在 0.8% 和 1.0% 两点，中径 4/5 的 O、X 型点均通过两种径向插值复核。'
                    f'1.2% 和 1.4% 的基准追踪中，分别只有 {retention[-2][2]} 条和 {retention[-1][2]} 条轨迹追满，'
                    '因此这两个点检出的周期点较少不能作为避开磁岛的证据。')
            +g.note('不同截点可能属于同一周期轨道。表中没有列出的绕转数仍有可能存在磁岛。'
                    '终态残差、自由边界重建、参考面电流的处理与离散误差均会影响比较，不能据此推断岛宽或临界比压。'))


def render_siesta(g, series):
    root = series.root
    def index():
        rows = []
        summary = []
        pending = []
        for i, beta in enumerate(g.bms, 1):
            key = f'b{2*i:02d}'
            if key in series.points:
                links = '<nav class="case-pages" aria-label="'+beta+'">' + ''.join(
                    g.link(root+'/'+key+('/'+s if s else ''),t) for s,t in PAGES) + '</nav>'
                base = root+'/'+key
                force = g.read(base+'/data/force.json')
                shifts = g.read(base+'/data/summary.json')['initial_to_final']
                final = force['ideal']
                summary.append([g.link(base,beta,'#result'), sci(force['initial']['fsq'],2),
                                sci(final['fsq'],2), f'{final["FSQ_fraction"]["edge_.9_to_1"]:.1%}',
                                pct(shifts['pressure']['shell_diff_L2rel']),
                                pct(shifts['Jphi']['shell_diff_L2rel'])])
                if not final['converged']:
                    pending.append(beta)
            else:
                links = '尚未计算'
            rows.append([beta+' · '+key, links])
        limits = ''
        if pending:
            subject = '已计算的工作点均' if len(pending)==len(series.points) else '、'.join(pending)+' 工作点'
            limits = g.note(subject+'未达到力平衡容差。终态庞加莱截面和周期轨道仅描述本次计算结束时的磁场。')
        return (g.para('各工作点独立进行 SIESTA-lyh 三维自由边界计算。可按名义体平均比压查找单点结果，也可直接对比各点的力平衡和剖面变化。')
                +g.io_index(('输入与计算',[('guide','参考平衡与计算域'),('points','按比压选择工作点')]),
                            ('后处理',[('comparison','力残差与剖面变化'),
                                  *([('retention','面电流与追踪完整性'),('periods','中径有理面与终态周期点')] if series.case=='Case4' else [])]))
                +g.h('guide','参考平衡与计算域')
                +g.para('参考边界与磁轴取自'+g.link(series.desc,'同一工作点的 DESC 平衡')+'。各点的温度、密度和线圈电流各不相同。'
                        '真空室采用同一套几何系数，各截面绕极向平均位置收缩 2%，计算网格延伸至调整后的真空室壁。')
                +(g.note('Case4 沿用 Case2 的 WOUT 接口。0.6% 点单独调整外扩网格斜率权重，七点采用相同的真空室几何。七个 DESC 平衡均含面电流势，'
                         'SIESTA 读取体电流并结合外场重建磁场，未把这部分面电流作为独立电流源加入。'
                         '参考有理面和终态周期点的差异不能单独归因于人工电阻。') if series.case=='Case4' else '')
                +g.h('points','按名义体平均比压选择')
                +g.para('每行对应一个工作点。先核对输入和迭代状态，再查看力平衡、一维剖面、二维截面与终态庞加莱图。数值验证分别检查磁场重建、平衡求解和磁力线追踪。')
                +'<div class="case-points">'+g.grid(['⟨β⟩ · 编号','计算与后处理'],rows,series.case+' 的独立工作点')+'</div>'
                +g.h('comparison','力平衡与剖面变化')
                +limits
                +g.para('点击比压可查看终态庞加莱截面。边缘占比为参考网格 0.9 ≤ ρ ≤ 1 对终态 F² 的贡献。压强和环向电流密度的变化取参考 LCFS 内壳平均剖面的相对 L² 差，各自以本工作点的初态为基准。')
                +g.grid(['⟨β⟩','初始 F²','终态 F²','边缘占比','压强变化','Jφ 变化'],summary,'各工作点的初末态比较',True)
                +(case4_middle(g,series) if series.case=='Case4' else ''))
    first = next(iter(series.points))
    g.render(root, g.TITLES[root], index, f'<a href="{first}/index.html">{series.points[first]} 计算结果 →</a>')
    sources = set()
    for key, beta in series.points.items():
        sources.add(render_case(g, series, root+'/'+key, beta))
    for method, base in series.methods.items():
        sources.add(render_case(g, series, base, '1.4%', method))
    assert len(sources) == 1, 'Different reference vessels in the same case family'


def render_case(g, series, base, beta, method=None):
    h, p, note, table = g.h, g.para, g.note, g.grid
    key = 'b14' if method else base.split('/')[-1]
    current = series.currents[key] if series.currents else None
    case4_reference = series.case == 'Case4' and not method and current is None
    full_review = series.case == 'Case2' or case4_reference or current is not None
    review_ratios = FULL_SCAN if full_review else RECHECK
    optimized = g.results[method] if method else None
    case2_method = bool(method and series.case=='Case2')
    if series.methods:
        first_method, second_method = (g.O21,g.O22) if series.case=='Case2' else (g.O1,g.O2)
        assert set(series.methods)=={first_method,second_method}
    name = g.TITLES[method] if method else ''
    data = base+'/data/'
    path = g.ROOT/data
    figroot = g.ROOT/base/'figures'
    def records(name):
        if not (path/name).is_file():
            return []
        with (path/name).open(encoding='utf8', newline='') as stream:
            return list(csv.DictReader(stream))
    def load(name):
        return g.read(data+name) if (path/name).is_file() else {}
    ref, stats, force = (g.read(data+s) for s in ('reference.json','summary.json','force.json'))
    if full_review:
        assert ref['case_series'] == series.case and ref['case'] == key
        assert ref['checkpoint_sha256']['ideal'] == ref['final_checkpoint_sha256']
    if case4_reference:
        review_ratios = case4_screened_ratios(ref, base)
        if 'wout_axis_check' in ref:
            assert ref['pressure_check']=='DESC pointwise 2 e n T', base
    tr, vessel = (g.read(data+s) for s in ('final_tracing.json','vessel.json'))
    residues = residue_files(path)
    if case4_reference:
        expected = {'residues_'+r.replace('/','_')+'.csv' for r in review_ratios}
        assert all(name in expected for _,name in residues), (base, residues, review_ratios)
    version = escape(ref['SIESTA_lyh'])
    refined, clearance = load('step_1024.json'), load('tf_clearance.json')
    finer = load('step_2048.json')
    if full_review:
        assert finer['steps_per_period'] == [1024,2048] and refined['steps_per_period'] == [512,1024]
        assert finer['n_field_periods'] == tr['periods'] and finer['section_phi_deg']==0
        assert finer['groups']['all'][2] == tr['traces']['all']['seeds']
        assert len(finer['changes']) == finer['all']['status_disagreements']
        assert sum(finer['status_codes'].values()) == tr['traces']['all']['seeds']
        assert finer['complete_count_2048'] == finer['status_codes']['0']
        assert ref['checkpoint_sha256']['initial'] == vessel['checkpoint_sha256']
    assert refined['steps_per_period'] == [tr['steps_per_period'], 2*tr['steps_per_period']]
    assert refined['n_field_periods'] == tr['periods']
    assert len(refined['changes']) == refined['all']['status_disagreements']
    # Extended cuts and baseline winding diagnostics use the same terminal field.
    # Only the Case2 b02 length study added seeds to the original sample.
    extended = load('step_check_8192.json')
    if case4_reference:
        assert not extended and tr['periods']==512, (base, 'Unexpected long-trace study')
    sampling = ''
    if current:
        assert extended['sha256']==ref['final_checkpoint_sha256']
        assert extended['angles_deg']==tr['phi_deg'] and extended['steps']==refined['steps_per_period']
        assert extended['periods']==8192 and tr['periods']==512
        original = extended['all']
        num, complete = original['seeds'], original['complete512']
        assert num==tr['seeds']==309
        assert 0 <= complete <= tr['traces']['all']['survive']
        assert 0 <= original['complete1024'] <= num
        assert abs(original['complete1024']-complete) <= len(original['classification_change']) <= num
        assert original['overlap_512_exact'], base
        assert abs(tr['traces']['all']['survive']-complete) <= len(original['old_vs_new_changes']) <= num
        sampling = (f'庞加莱图从 {num} 个起点出发，每场周期积分 {extended["steps"][0]} 步。'
                    f'其中 {complete} 条磁力线追满 {extended["periods"]} 个场周期。')
    elif extended:
        length, alternate = load('length_check.json'), load('alternate_check.json')
        assert all(d['sha256']==ref['final_checkpoint_sha256'] for d in (extended,length,alternate))
        assert extended['angles_deg']==tr['phi_deg'] and extended['NFP']==tr['grid']['nfp']
        assert extended['steps']==refined['steps_per_period']==length['steps']
        assert extended['periods']==alternate['periods']==8192 and tr['periods']==512
        assert extended['periods'] in length['periods'] and length['overlap_512_exact']
        original, extra = extended['all'], extended['extra']
        assert original['seeds']==tr['seeds'] and original['complete512']==tr['traces']['all']['survive']
        assert original['overlap_512_exact'] and not original['old_vs_new_changes']
        assert extra['seeds']==len(extra['seed_rho_u_rad'])==extra['complete512']
        assert extra['seeds']==2*extra['seeds_in_target_region']
        assert all(not d['classification_change'] and d['complete512']==d['complete1024'] for d in (original,extra))
        assert length['seeds']==original['seeds_in_target_region'] and length['radius_window']==[.2,.5]
        num = original['seeds'] + extra['seeds']
        complete = original['complete512'] + extra['complete512']
        sampling = (f'庞加莱图采用 {num} 个起点，每场周期积分 {extended["steps"][0]} 步。'
                    f'其中 {complete} 条磁力线追满 {extended["periods"]} 个场周期，'
                    f'其余 {num-complete} 条离开外侧插值区。')
    assert vessel['adjusted_sha256'] == ref['wall_sha256']
    assert all(entry['adjusted']['group_min_m']>0 for entry in clearance.values())
    init, res, fin = force['initial'], force['resist'], force['ideal']
    rf, sf = stats['reference'], stats['final']
    selected = ref.get('selected')
    selector = '所用参考解为 <code>'+escape(selected)+'</code>。' if selected else ''
    j = list(series.currents).index(key) if current else g.bms.index(beta)
    assert vessel['case'] == key
    assert ref['sha256'] == rf['sha256']
    assert isclose(float(rf['beta_nominal_percent']), ref['nominal_beta_percent'])
    assert isclose(ref['nominal_beta_percent'], float(beta[:-1]))
    assert len(ref['currents_A']) == len(ref['extcur']) == 10
    if method:
        expected = 'M1' if method==first_method else 'M2'
        assert ref['method']==expected
        if case2_method:
            accepted = optimized['checks']
            assert (selected,ref['sha256'])==(accepted['tag'],accepted['sha256'])
            assert ref['source_reference_sha256']==accepted['source']
            assert ref['pressure_check']=='DESC pointwise 2 e n T'
            assert isclose(float(optimized['a'][1]),rf['beta_DESC_percent'],rel_tol=1e-8)
        else:
            assert (selected,ref['sha256'])==OPTIMIZED[expected]
        assert isclose(float(optimized['a'][6]),ref['toroidal_flux_Wb'],rel_tol=1e-9)
        assert isclose(rf['p_edge_Pa']/rf['p_axis_Pa'],optimized['checks']['profile_ratios'][2],rel_tol=1e-6)
        coil_kA = optimized['b'][1:11]
        reference = g.read(series.root+'/b14/data/reference.json')
        if case2_method:
            assert accepted['source']==reference['sha256']
            assert ref['wall_sha256']==reference['wall_sha256']
            assert ref['SIESTA_exe_sha256']==reference['SIESTA_exe_sha256']
        assert ref['groups']==reference['groups'] and ref['coil_sha256']==reference['coil_sha256']
        for coil_A, factor, reference_A, scale in zip(ref['currents_A'], ref['extcur'],
                                                        reference['currents_A'], reference['extcur']):
            assert isclose(coil_A, factor*reference_A/scale, abs_tol=1e-6)
    else:
        coil_kA = [row[j] for row in series.coils[1:11]]
        assert isclose(float(series.parameters[6][j]),ref['toroidal_flux_Wb'],rel_tol=1e-9), base
        assert isclose(float(series.parameters[1][j]),rf['beta_DESC_percent'],rel_tol=1e-8), base
    assert ref['groups']==['MC1','MC2','MC3','MC4','TFC10','TFC32','TFC70','IVPFC1','IVPFC2','OVPFC3']
    assert all(abs(float(coil_kA[i])*1000-v)<1e-6 for i,v in enumerate(ref['currents_A']))
    assert len(vessel['source_sha256']) == 64
    assert vessel['mode'] == 'full'
    coeffs = check_vessel(path,vessel)
    patch = path/'numerics.patch'
    if patch.is_file():
        patch_bytes = patch.read_bytes()
        assert ref['patch_sha256'] in {sha256(b).hexdigest() for b in (patch_bytes,patch_bytes.replace(b'\r\n',b'\n'))}
        old,new = numerical_settings(path)
    else:
        assert not ref.get('patch_sha256'), ('Missing numerical patch',base)
    assert vessel['n_plasma'] + vessel['n_ext'] == vessel['n_total'] == sf['nrad']
    assert sf['plasma_nrad'] == vessel['n_plasma']
    assert all(isclose(force[k]['fsq'], stats[z]['fsq'], rel_tol=1e-8) for _,k,z in STAGES)
    assert isclose(fin['fsq'], tr['fsq'], rel_tol=1e-8)
    assert tr['iteration'] == fin['iteration']
    assert all(tr['grid'][k] == sf[k] for k in ('nrad','plasma_nrad','mpol','ntor','nfp'))
    input0, inputR, inputF = (namelist(path/(n+'.jcf')) for _,n,_ in STAGES)
    run_prefix = 'a2' if current else 'c'+series.case.removeprefix('Case')
    assert input0['RESTART_EXT']==run_prefix+key, base
    assert inputR['RESTART_INPUT_EXT']==input0['RESTART_EXT']+'_final'
    assert inputF['RESTART_INPUT_EXT']==inputR['RESTART_EXT']+'_final'
    assert int(input0['NSIN']) == sf['plasma_nrad']
    assert inputF['LRESISTIVE'].upper().strip('.') in ('F','FALSE')
    wall_rho = (sf['nrad']-1)/(sf['plasma_nrad']-1)
    def loc(slug):
        return base+('/'+slug if slug else '')
    def nav(slug):
        links = [g.link(method,'优化方法') if method else g.link(series.root,'工作点索引','#'+key if current else '')]
        for s,t in PAGES:
            links.append(f'<strong aria-current="page">{t}</strong>' if s==slug else g.link(loc(s),t))
        section = '/'+slug if slug else ''
        def cross_page(label,buttons):
            return ('<nav class="io-row" aria-label="'+label+'"><span class="io-label">'+label+'</span>'
                    '<div class="io-links">'+''.join(buttons)+'</div></nav>')
        def switch(label,choices):
            buttons = [f'<strong aria-current="true">{text}</strong>' if dest==base
                       else g.link(dest+section,text) for dest,text in choices]
            return cross_page(label,buttons)
        result = '<div class="case-switch">'
        if current:
            result += switch('电流 (kA)',[(series.point_path(tag),text) for tag,text in series.points.items()])
        elif not method:
            result += switch('切换比压', [(series.root+'/'+tag,text) for tag,text in series.points.items()])
        if key=='b14' and series.methods:
            result += switch('切换平衡',[(series.root+'/b14','1.4% 参考平衡'),
                                (series.methods[first_method],'方法一 · 单纯形变'),(series.methods[second_method],'方法二 · 剖面调整')])
            if not method and series.case=='Case1':
                links.append(g.link(g.CURRENT_ISLANDS,'分析二 · 电流扫描','#x0000'))
        result += cross_page('切换栏目',links)+'</div>'
        if method:
            result += p('本页的 REF、参考 LCFS 和参考磁轴取自'+g.link(method,name,'#geometry')+'的 1.4% DESC 优化平衡。'
                        +'SIESTA 使用该解的体电流和对应的十组线圈电流。')
        return result
    def has(name):
        return (figroot/(name+'.png')).is_file()
    def plot(name,label):
        return g.figure(name,label,at=base+'/figures')
    def opt(name,label):
        return plot(name,label) if has(name) else ''
    def gallery(rows,style=''):
        images = ''.join(opt(name, label) for name, label in rows)
        return '<div class="gallery siesta-plots'+style+'">'+images+'</div>' if images else ''
    def duo(name,caption):
        return gallery([(name+'_'+s,caption+' · φ = '+phi+'°') for s,phi in [('000','0'),('090','90')]])
    def download(f,label):
        return f'<a download href="{g.prefix}{data}{escape(f)}">{escape(label)}</a>'

    stop = ('达到力平衡容差' if fin['converged'] else
            '达到迭代上限，力平衡尚未收敛' if fin['termination_reason']=='iteration_limit' else
            '纯理想段结束，力平衡尚未收敛')
    def vessel_text():
        def mm(field):
            value = vessel.get(field)
            return '—' if value is None else f'{value*1000:.4f}'
        rows = [['参考 LCFS',mm('original_lcfs_gap_m'),mm('min_gap_m')]]
        for name in ('TFC10','TFC32','TFC70'):
            rows.append([name+' 中心线', *[f'{1000*clearance[name][k]["group_min_m"]:.3f}'.replace('-','−')
                                          for k in ('original','adjusted')]])
        return (p('原真空室壁与 TFC10 和 TFC32 的部分线圈中心线相交。为使线圈中心线位于求解域外，各工作点统一调整真空室截面，保留各自的参考平衡和线圈设置。')
                +p('原表共 61 组傅里叶系数，列序为 <code>m n R Z</code>。SIESTA 输入采用 <code>n m R Z</code>。R 用余弦展开，Z 用正弦展开，谐波相位为 m·u − 2nφ。保留 m = 0 的系数，将 m &gt; 0 的 R、Z 系数均乘以 0.98。每个截面绕其极向平均位置收缩 2%。')
                +table(['几何对象','原间距 (mm)','调整后间距 (mm)'],rows,'真空室与参考边界、线圈的间距',True)
                +p('参考 LCFS 一行列出到真空室壁的最小间距，取非负值。线圈各行列出每组中心线到三维壁面的最小有符号距离，室内取负、室外取正。未计入绕组、支撑和壁厚。')
                +p(f'参考 LCFS 为第 {sf["plasma_nrad"]} 个全网格面。计算壁与调整后真空室重合，位于第 {sf["nrad"]} 个全网格面，ρ = {wall_rho:.6g}。')
                +(p(escape(vessel['note'])) if vessel.get('note') else ''))

    def build_notes():
        identity = f'SIESTA-lyh <code>{version}</code>'
        if full_review:
            identity += f'（可执行文件 SHA-256 前 16 位 <code>{escape(ref["SIESTA_exe_sha256"][:16])}</code>）'
        if not patch.is_file():
            return (h('build','本算例的数值设置')
                    +p('本次计算使用 '+identity+'。初始化的安培回代相对残差为 '
                       +sci(ref["pc_helmholtz_ampere_error"])+'。该量衡量离散初始化电流源的回代精度，与外层力平衡残差不同。'))
        fac = f'{old["fac"]:g} → {new["fac"]:g}'
        ftol = sci(old['ftol'],1)+' → '+sci(new['ftol'],1)
        rows = [['<code>grid_extension.f90</code> · <code>fac</code>',fac,
                 '为避免参考序列 1.4% 工作点的外扩网格雅可比翻转，减小由 LCFS 内侧差分估计的径向斜率权重。'],
                ['<code>pchelms.f90</code> · <code>ftol</code>',ftol,
                 '参考序列 0.2% 工作点原先未通过安培回代检验，因而收紧 PCHELMS 内部的 GMRES 线性求解容差。']]
        if full_review:
            rows[0][2]='减小由 LCFS 内侧差分估计的径向斜率权重，控制外扩网格的雅可比。'
            rows[1][2]='收紧 PCHELMS 内部的 GMRES 线性求解容差，控制初始化电流源的安培回代误差。'
        geometry = ''
        if case4_reference:
            assert new['fac']==(.17 if key=='b06' else .25)
            jac = vessel['jacobian']
            assert all(jac[k]['negative_everywhere_sampled'] for k in ('native','dense'))
            if key=='b06':
                assert ref['grid_extension_weight']==.17
                geometry = note('沿用其余六点的 fac = 0.25 时，求解前的外扩截面检查在靠近真空室处发现网格折叠。'
                                '保持 WOUT、线圈、真空室和迭代参数不变，仅在本点的独立构建中取 fac = 0.17。'
                                '两次检查均按 1024 × 192 个角向位置估算外扩截面的有向面积因子，并检查径向区间内的极值。'
                                '估计最小值从 −0.00384 m² 变为 0.00332 m²。'
                                '该量的符号约定与程序三维雅可比不同。'
                                f'实际网格的加密核对中，外侧三维雅可比最大值为 {sci(jac["dense"]["outer_max_m3"])} m³，'
                                '采样范围内保持负号。')
        if current and key=='x0016':
            trial = ref['grid_extension_check']
            jac = vessel['jacobian']
            assert trial['fac']==new['fac'] and trial['failed_max_g']>0
            assert all(jac[k]['negative_everywhere_sampled'] for k in ('native','dense'))
            geometry = note(f'沿用其余点的 fac = {trial["rejected_fac"]} 时，初始化在第 {trial["failed_half_mesh_js"]} 个半网格位置停止，'
                            f'雅可比最大值为 {sci(trial["failed_max_g"])} m³，局部变号。'
                            f'本点仅将 fac 调至 {new["fac"]}，保留相同的 WOUT、线圈、真空室和迭代设置。'
                            '原角网格和加密至 192 × 160 的角网格均检查了全部 164 个径向区间，雅可比在所有采样点均为负。'
                            f'加密后外扩区的雅可比最大值为 {sci(jac["dense"]["outer_max_m3"])} m³。')
        return (h('build','本算例的数值设置')
                +p(f'本次计算使用基于 {identity} 的算例专用构建。为覆盖完整的调整后真空室，修改了以下两个数值常量。')
                +table(['源文件与常量','原值 → 本次值','用途'],rows,'数值构建差异')
                +geometry
                +p('两处改动均保留原物理方程和边界条件。初始化仍以 10⁻⁸ 为安培回代的相对验收阈值。线性求解的内部 <code>ftol</code> 与输入文件中控制外层力平衡的 <code>FTOL</code> 分开设置。')
                +p(f'本例实际安培回代相对残差为 {sci(ref["pc_helmholtz_ampere_error"])}。该量衡量离散初始化电流源的回代精度，与下文的力平衡残差不同。')
                +p(download('numerics.patch','下载本算例的两处数值修改')+'。'))

    def axis_current_check():
        if 'wout_axis_check' not in ref:
            return ''
        check = ref['wout_axis_check']
        shape = 'Case1 的 p₀(1 − 0.99ρ²)²' if series.case=='Case1' else 'Case2 的 p₀(1 − 0.99ρ⁴)²'
        if case2_method:
            shape = '本方法的 DESC 总压强 2en(ρ)T(ρ)（T 以 eV 计）'
        elif case4_reference:
            shape = '该点 DESC 的实际总压强 2en(ρ)T(ρ)（T 以 eV 计）'
        coarse, fine = check['grid49'], check['grid113']
        assert check['delta_u'] < .05 and max(check['delta_v'],check['delta_v_identity']) < 1e-6
        status = ('原始采样通过逐点检查。' if coarse['raw_test'] else
                  '原始采样有点未通过逐点相对误差检查。靠近轴时，除以很小的 2ρ 会放大两种计算间的绝对误差。')
        return (h('axis-current','DESC 到 WOUT 的近轴电流核对')
                +p('真空室核验用 DESC 直接导出的 <code>desc_raw.nc</code>，对应 <code>vessel.json</code> 的 <code>reference_wout_sha256</code>。'
                   'SIESTA 读取 <code>wout_regular.nc</code>，对应 <code>reference.json</code> 的 <code>wout_sha256</code>。')
                +p('仅对轴上电流的 (0, 0) 系数使用近轴外推。记 U = ⟨J<sup>θ</sup>√g⟩/(2ρ)，V = −⟨J<sup>ζ</sup>√g⟩/(2ρ)，尖括号为 DESC 角网格上的算术平均。'
                   '由包围电流独立计算 V<sub>I</sub> = −(dIφ/dρ)/(4πρ)，先比较 2ρV 与 2ρV<sub>I</sub>，再比较两者外推到轴上的 V 与 V<sub>I</sub>。')
                +p(status+'下表给出 0.00015 ≤ ρ ≤ 0.01 范围内四次拟合的截距。WOUT 使用第一行的 U 和 V，第二行只用于加密复核。')
                +table(['角网格','轴上 U (A)','轴上 V (A)','轴上 V<sub>I</sub> (A)','最大 |2ρ(V − V<sub>I</sub>)| (A)'],
                       [[label,*[f'{v:.8g}' for v in row['axis_fit']],sci(row['max_unscaled_difference'],2)]
                        for label,row in [('49 × 49',coarse),('113 × 113',fine)]],'轴上电流零模与加密核对',True)
                +p(f'在 {ref["wout_surfs"]} 个 WOUT 径向面上，压强与 {shape} 的最大绝对差为 '
                   +sci(check['pressure_error_Pa'],2)+' Pa。该对照限于输入转换。'))

    def compare_endpoints():
        """Use the same symmetry cuts and the same reference-grid band in all three fields."""
        rows = []
        for route,label in [(series.root+'/b14','优化前'),(series.methods[first_method],'方法一'),
                            (series.methods[second_method],'方法二')]:
            folder = route+'/data/'
            forces = g.read(folder+'force.json')
            assert not forces['ideal']['converged']
            checks = g.read(folder+'orbit_checks.json')
            mid = {}
            for ratio in FULL_SCAN:
                points = common_roots(checks.get(ratio,{'rows':[]}))
                mid[ratio] = [x for x in points if all(.2<=z['rho']<=.9 for z in (x,x['native'],x['alternate']))]
            both = [ratio for ratio,xs in mid.items() if {x['kind'] for x in xs}=={'O','X'}]
            def half(kind):
                return '、'.join(f'{rho:.4f}' for rho in sorted(x['rho'] for x in mid['1/2'] if x['kind']==kind)) or '—'
            rows.append([g.link(route+'/topology',label,'#islands'),sci(forces['ideal']['fsq'],2),
                         '、'.join(both) or '—',half('O'),half('X')])
        return (h('islands','1.4% 比压下的三组终态')
                +p('按各自 DESC 参考网格的 0.2 ≤ ρ ≤ 0.9 筛选。初筛截点和两种插值加密求得的同型根均须位于这一区间。'
                   '表中列出同时有 O、X 两类截点的绕转数，以及通过复核的 1/2 初筛截点的 ρ。点击各行名称可查全域结果。')
                +table(['平衡输入','终态 F²','同时检出 O、X 的 |ι|','1/2 的 O 点 ρ','1/2 的 X 点 ρ'],
                       rows,'中间区域的终态周期点对照',True)
                +p('方法一的 1/2 截点仍在中外侧。方法二的内侧 1/2 截点分布在 ρ = 0.2 两侧，表中仅列出区间内的点。'
                   '外侧截点单独核验，见各方法的 1/2 周期点阶段对照。方法一的 8/15 仅有 O 型截点通过两种插值复核。')
                +p(g.link(loc('topology'),'查看本方法的 1/2 周期点阶段对照','#half-stages')+'。')
                +note('三组终态均未达到力平衡容差。各组 ρ 对应的实际几何不同，同一轨道也可多次穿过截面。'
                      '两类点同时出现不能确定它们属于同一岛链，表中位置之差不能作为岛宽。'))

    def home():
        elapsed = [force[k]['elapsed_s'] for _,k,_ in STAGES]
        tol = sci(fin['ftol'],1)
        eta = float(inputR['ETA_FACTOR'].replace('D','E').replace('d','e'))
        steps = int(fin['iteration'])-1
        mp = f"，{ref['mpi_ranks']} 个 MPI 进程" if ref.get('mpi_ranks') else ''
        subs = f"，每批 {ref['resist_substeps']} 个子步" if ref.get('resist_substeps') else ''
        flux = f"参考总环向磁通为 {ref['toroidal_flux_Wb']:.7g} Wb。" if ref.get('toroidal_flux_Wb') is not None else ''
        ns = f"{ref['wout_surfs']} 层 " if ref.get('wout_surfs') else ''
        mgrid = ('外场网格为 '+' × '.join(map(str,ref['mgrid_shape']))+'，最后一维覆盖一个场周期。') if ref.get('mgrid_shape') else ''
        K = rf.get('DESC_surface_Krms_Am')
        sheet = f'面电流密度 RMS 为 {K:.3g} A/m。' if K is not None else ''
        amp = [['求解器',f'SIESTA-lyh <code>{version}</code> · '+g.link(loc("checks"),"本算例的数值构建","#build")+f'，自由边界{mp}，每进程 {input0["OMP_THREADS"]} 个 OpenMP 线程'],
               ['谱与径向网格',f'NFP = {sf["nfp"]}，M = {sf["mpol"]}，每场周期 N = {sf["ntor"]}。参考域 {sf["plasma_nrad"]} 层，外扩 {vessel["n_ext"]} 层'],
               ['参考边缘压强',f'{rf["p_edge_Pa"]:.6g} Pa'],
               ['参数',f'ETA_FACTOR 初值 {eta:g}，LADD_PERT = {inputR["LADD_PERT"]}，FTOL = {tol}'],
               ['求解用时',f'初始化 {elapsed[0]:.1f} s，电阻段 {elapsed[1]:.1f} s，纯理想段 {elapsed[2]:.1f} s，共 {sum(elapsed):.1f} s']]
        islands = ''
        axis_hint = '终态磁轴由磁力线返回映射拟合。'
        if case4_reference:
            assert K is not None and K>0
        if method or full_review:
            checks = load('orbit_checks.json')
            robust = [r for r in review_ratios if r in checks and
                      {x['kind'] for x in common_roots(checks[r])} == {'O','X'}]
            edge = fin['FSQ_fraction']['edge_.9_to_1']
            finding = ('在 |ι| = '+'、'.join(robust)+' 处，两种径向插值均复现了 O 型和 X 型周期点。'
                       if robust else '')
            islands = p(f'终态 F² 的 {edge:.1%} 来自参考网格 0.9 ≤ ρ ≤ 1。'+finding)
            half_note = ''
            if not case4_reference and '1/2' in checks and checks['1/2']['rows']:
                half = common_roots(checks['1/2'])
                kinds = '、'.join(sorted({x['kind'] for x in half}))
                half_note = (f'在 |ι| = 1/2 处，初筛的 {len(checks["1/2"]["rows"])} 个截点中，有 {len(half)} 个同时通过两种插值复核'
                             + (f'（{kinds} 型）。' if kinds else '。'))
            islands += p(half_note+g.link(loc('topology'),'查看周期轨道和逐组复核结果','#islands')+'。'
                         +'截点数不能用于推断岛宽或岛面积。')
        if 'axis_crosscheck' not in ref and (method or (path/'axis_search.json').is_file()):
            axis_hint = '图中拟合轴只用于定位和估计绕转数。近轴搜索未独立确认对应的椭圆型固定点。'
        if current:
            source = (g.link(series.desc,'分析二的等压温密组合','#control')+f'，温度倍率 t = {current["t"]:g}。'
                      f'名义 ⟨β⟩ = {beta}，'+g.link(series.desc,'电流分解','#currents')+
                      f'给出 |I<sub>Redl</sub>(1)| = {current["I"]:.3f} kA，'
                      f'平衡自身的 I<sub>eq</sub>(1) = {current["eq_A"]/1000:.3f} kA。'
                      +g.link(series.desc,'线圈电流','#series-coils')+'取自同一工作点')
        elif method:
            source = g.link(method,name+'的平衡','#balance')+'和'+g.link(method,'线圈设置','#coils')
        else:
            source = g.link(series.desc,series.case+' 的 '+beta+' 参考平衡','#'+key)
        compare = [('islands','三组终态对照')] if case2_method else []
        return (g.io_index(('输入',[('input','参考平衡与外场'),('vessel','真空室与计算壁'),('clearance','线圈间隙')]),
                           ('计算',[('run','网格与迭代阶段')]),
                           ('后处理',[('summary','零维量与残差'),('result','终态庞加莱图'),*compare]))
                +h('input','参考平衡与外场')
                +p('采用'+source+f'。{selector}DESC {escape(ref["DESC"])} 导出 {ns}WOUT 接口数据。{flux}十组线圈按本工作点的电流组合外场。{mgrid}')
                +(p('对照优化前后的'+g.link(method,'平衡参数','#balance')+'、'+g.link(method,'线圈电流','#coils')+'、'
                    +g.link(method,'旋转变换','#rational')+'和'+g.link(method,'磁面截面','#geometry')+'。') if case2_method else '')
                +p('REF 表示 DESC 给出的输入平衡。下文的参考最外闭合磁面（LCFS）和磁轴均取自 REF。')
                +(p('Case4 参考平衡取 k = 1、q = 2、η = 0.01。温度与密度的归一化剖面均为 0.01 + 0.99(1 − ρ²)²，'
                    '因此 p/p₀ = [0.01 + 0.99(1 − ρ²)²]²。此处 η 表示温密剖面的边轴比，与 SIESTA 人工电阻无关。')
                  if case4_reference else '')
                +(note(f'该点 DESC 的面电流密度按参考 LCFS 面积加权，均方根为 {K/1000:.3f} kA/m。'
                       '这部分电流参与了参考自由边界平衡。SIESTA 沿用 Case2 的初始化方式，未将 DESC 面电流势作为独立源传入。')
                  +p('WOUT 中的 <code>currumnc</code>、<code>currvmnc</code> 表示带雅可比权重的体电流分量。'
                     '适配时补入十组线圈权重和组名，并修正轴上的电流系数。PCHELMS 对体电流作离散投影，'
                     'BMW 结合线圈场与等离子体电流计算边界矢势。参考几何及磁场仍保留原平衡的信息。'
                     '因此，安培回代通过只能确认投影后的电流源得到重建，不能保证 INIT 与 REF 的拓扑相同。')
                  if case4_reference else note(f'DESC 参考平衡包含独立面电流势。{sheet}WOUT 接口传递体电流，本次 SIESTA 计算没有另加该面电流。REF 与 SIESTA 初态 INIT 的差异包含磁场重建和离散的影响。'))
                +h('vessel','真空室与计算壁')+vessel_text()
                +plot('vessel','真空室几何与参考 LCFS')
                +h('clearance','TF 线圈的局部间隙')
                +p('图中每组取一条距原真空室壁最近或穿入最深的线段。TFC10、TFC32 各自沿这条线段落在原真空室内的长度为 42.80 mm 和 8.88 mm，对应的最大穿入深度为 3.418 mm 和 0.133 mm。调整后 TFC70 的最近点转移到另一条线段，整组最小间隙见表。')
                +opt('tf_clearance','同一线段上缩小真空室前后的三维有符号距离')
                +p(g.link(loc('files'),'查看输入与真空室数据','#inputs')+'。')
                +h('run','网格、运行参数与迭代阶段')
                +table(['项目','参数与取值'],amp,'运行条件')
                +'<ol><li><strong>初始化（INIT）</strong>　PCHELMS 根据体电流、线圈与边界条件重建初始状态。</li>'
                +f'<li><strong>电阻段（RES）</strong>　程序接受 {res["accepted_batches"]} 批人工电阻扩散{subs}，保存电阻段末态。</li>'
                +f'<li><strong>纯理想段（FINAL）</strong>　从 RES 重启，关闭电阻，执行 {steps} 次纯理想更新尝试。</li></ol>'
                +h('summary','各阶段的力残差、最低压强与体平均比压')
                +p(f'<strong>{stop}。</strong> F² 从 {sci(init["fsq"])} 变为 {sci(fin["fsq"])}，全程{change(init["fsq"], fin["fsq"])}。')
                +table(['阶段','F²（程序值）','最低压强 (Pa)','参考 LCFS 内 β (%)'],
                    [[label,sci(force[k]['fsq']),f"{force[k]['p_min']:.6g}",f"{stats[z]['domains']['inner']['beta_percent']:.6f}"] for label,k,z in STAGES],
                    'SIESTA 三阶段',True)
                +h('result','终态庞加莱图')
                +p(f'{stop}。图中追踪 FINAL 磁场，参考 LCFS 和磁轴仅用于对照。'+axis_hint)
                +plot('final_poincare','终态磁力线、参考 LCFS、磁轴与计算区域')
                +(p(sampling+g.link(loc('checks'),'查看追踪长度对照','#poincare')+'。') if extended else '')
                +step_warning()+islands
                +(compare_endpoints() if case2_method else '')
                +p(g.link(loc('topology'),'查看各环向位置的庞加莱图和拓扑诊断','#cuts')+'。'))

    def balance():
        frac = fin['FSQ_fraction']
        log_b = [x.get('DIV_B_log_last_pre_diffusion') for x in (init, fin)]
        log_p = [x.get('B_GRAD_P_log_last_pre_diffusion') for x in (init, fin)]
        additional = ''
        if None not in [*log_b, *log_p]:
            additional = p(f'从 INIT 到 FINAL，程序记录的 ∇·B 均方根由 {sci(log_b[0])} 变为 {sci(log_b[1])}，B·∇p 均方根由 {sci(log_p[0])} 变为 {sci(log_p[1])}。')
        phys = load('force96.json')
        common = ''
        diagnostics = []
        if phys:
            stages = [s for s in ('REF','INIT','RES','FINAL') if s in phys]
            regions = [('0 < ρ < 1','inner'),('0.2 ≤ ρ < 0.9','middle'),('0.9 ≤ ρ < 1','edge')]
            diagnostics.append(('physical','分区残差'))
            common = (h('physical','同一离散下的力平衡')
                +p('令 F = J × B − ∇p，J = ∇ × B / μ₀。相对残差 ε = ‖F‖₂ / ‖∇p‖₂ 的两个范数均按体积积分。平行分量为 −b·∇p。')
                +table(['区域或指标',*stages],[[title,*[f"{phys[z][region]['ratio']:.3%}" for z in stages]] for title,region in regions]+
                  [['内域力密度 RMS (N/m³)',*[f"{phys[z]['inner']['total']:.2f}" for z in stages]]],'统一离散下的力平衡',True)
                +note('REF 经过谱截断和径向差分。表中数值反映同一离散下的场，近轴精度受网格限制。'))
            if has('force_profiles'):
                diagnostics.append(('radial','一维力密度剖面'))
                common += h('radial','径向力密度与压强梯度')+plot('force_profiles','径向力密度、平行与垂直分量及压强梯度')
            if has('force_sections'):
                diagnostics.append(('sections','二维力密度截面'))
                common += h('sections','力密度的二维分布')+plot('force_sections','共同截面上的力密度 |J × B − ∇p|')
        row = [[label, sci(x['fsq']),f"{x['peak_rho']:.5f}",f"{x['FSQ_fraction']['edge_.9_to_1']:.2%}",
                f"{x['FSQ_fraction']['external_gt_1']:.3%}"] for label,x in [('INIT',init),('RES',res),('FINAL',fin)]]
        return (g.io_index(('计算',[('energy','迭代与约束'),('history','程序力残差')]),
                           ('后处理',diagnostics))
                +h('energy','迭代步长与压强约束')
                +p('以'+g.link(loc(''),'输入与计算','#run')+'中的三阶段记录为依据，分别检查迭代过程和终态力平衡。')
                +opt('history','磁能、内能、总势能、最低压强、位移与约束误差')
                +p(f'电阻扩散接受 {res["accepted_batches"]} 批，拒绝 {res["rejected_batches"]} 批。'
                    +f'纯理想段因压力约束更换方向 {fin["replaced_direction"]} 次，记录到 {fin["unchanged_steps"]} 次零位移。重启时第一次残差评估不计为更新。')
                +additional
                +h('history','程序力残差与逐层贡献')
                +p('F² 取 SIESTA 未作列缩放的 MHD 力残差，由协变与逆变力谱收缩并按体积加权。表中最大贡献层和区域份额均指同一阶段的 F²。')
                +table(['阶段','F²','峰值 ρ','0.9 ≤ ρ ≤ 1','ρ > 1'],row,'径向残差分布',True)
                +p(f'F² 在电阻段{change(init["fsq"], res["fsq"])}，纯理想段{change(res["fsq"], fin["fsq"])}。'
                  +f'终态最大单层贡献位于 ρ = {fin["peak_rho"]:.5f}。参考 LCFS 内边缘区贡献 {frac["edge_.9_to_1"]:.2%}。')
                +plot('01_force','F² 沿迭代的变化与各径向网格层的贡献')
                +common)

    def profiles():
        diff = stats.get('initial_to_final',{})
        rows = []
        if 'pressure' in diff and 'Jphi' in diff:
            for title,k in [('REF → INIT 壳平均','initial_vs_DESC_shell_L2rel'),
                            ('REF → FINAL 壳平均','final_vs_DESC_shell_L2rel'),
                            ('INIT → FINAL 壳平均','shell_diff_L2rel')]:
                rows.append([title,pct(diff['pressure'][k]),pct(diff['Jphi'][k]),'—'])
        if 'volume_relative_L2' in diff:
            vol = diff['volume_relative_L2']['inner']
            rows.append(['INIT → FINAL 三维',pct(vol['p']),pct(vol['Jphi']),pct(vol['Bvec'])])
        contrast = (table(['内域相对 L² 变化','压强 p','环向电流密度 Jφ','磁场矢量 B'],rows,'压强、电流和磁场的变化',True)
                  +p('壳平均压强按体积加权，环向电流密度按截面积加权。三维差异按体积加权。相对变化以箭头左侧的范数归一化。')) if rows else ''
        if 'p_sigma_peak_rho' in sf:
            contrast += p(f'终态壳内压强标准差在 ρ ≈ {sf["p_sigma_peak_rho"]:.4f} 处达到约 {sf["p_sigma_peak_Pa"]:.4g} Pa。')
        check = sf.get('pressure_check',{}).get('8x')
        dense = ''
        if check:
            loc = check['min_location']
            shape = ' × '.join(map(str,check['angular_shape']))
            dense = p(f'终态在原角网格上的最低压强为 {sf["p_min"]:.6g} Pa。将角采样加密至 {shape} 后，'
                      +f'最低值为 {check["min_Pa"]:.6g} Pa，位于 ρ = {loc["rho"]:.5f}、u = {loc["theta_deg"]:.2f}°、φ = {loc["phi_deg"]:.2f}°。'
                      +f'共 {check["sample_count"]:,} 个采样点，其中 {check["negative_samples"]:,} 个为负压。')
        current = [['REF',f'{rf["Iphi_lcfs_A"]/1000:.5f}','—']]
        for label,_,st in STAGES:
            x = stats[st]
            current.append([label,f'{x["Iphi_lcfs_A_lininterp"]/1000:.5f}',f'{x["absolute_J_rms_outside_Am2"]/1000:.5g}'])
        thermal = duo('thermal','压强与环向体电流')
        parallel = duo('parallel','平行电流和电流密度模')
        planes = []
        if thermal:
            planes.append(('thermal','压强与环向电流'))
        if parallel:
            planes.append(('parallel','平行电流'))
        if has('field_strength'):
            planes.append(('field','磁场强度'))
        return (g.io_index(('后处理',[('integrals','比压与电流'),('differences','初末态差异')]),
                           ('一维剖面',[('pressure','压强'),('current','电流'),('exterior','近轴与外域')]),
                           ('二维截面',planes),
                           ('数值核验',[('minimum','最低压强')] if dense else []))
                +h('integrals','体平均比压与包围电流')
                +p('ρ 在参考 LCFS 内为归一化环向磁通的平方根，ρ > 1 标记外扩网格。迭代后仍使用参考几何，同一 ρ 上的点可能属于不同磁力线或磁岛。')
                +p('β 按 2μ₀∫p dV / ∫B² dV 计算。'
                   +f'终态在参考 LCFS 内为 {sf["domains"]["inner"]["beta_percent"]:.6f}%，计入外域后为 {sf["domains"]["all"]["beta_percent"]:.6f}%。')
                +table(['阶段','参考 LCFS 包围电流 (kA)','外域 |J| RMS (kA/m²)'],current,'环流和外域电流', True)
                +p('SIESTA 的包围电流在参考 LCFS 相邻的两个半网格层间插值。外域电流密度 RMS 排除 LCFS 和计算壁两层。')
                +h('differences','壳平均量与三维场的变化')+contrast
                +h('pressure','压强剖面与壳内变化')
                +plot('pressure','壳平均压强、差值、径向导数与角向标准差')
                +h('current','电流密度与包围电流')
                +p('Jφ 为柱坐标物理分量，J∥ = J·B / |B|，J∥/B = J·B / B²。后两者采用体积权重。REF 只包含体电流。J∥ 代表总平行电流，不能直接解释为自举电流。')
                +plot('current','环向、平行电流密度及包围电流')
                +h('exterior','近轴与参考边界外侧')
                +opt('exterior','近轴电流、外压与参考边界外电流')
                +(h('thermal','压强与环向体电流截面')+thermal if thermal else '')
                +(h('parallel','平行电流与电流密度模截面')+parallel if parallel else '')
                +(h('field','磁场强度截面')+plot('field_strength','磁场强度与局部差异') if has('field_strength') else '')
                +(h('minimum','角向网格加密后的最低压强')+dense if dense else ''))

    def refined_closure(checks):
        """Match each independent cross-check to a refined root, not the coarse seed."""
        direct = load('dop_refined_check.json')
        assert direct['case']==(key if case4_reference else ref['method']) and direct['sha256']==ref['final_checkpoint_sha256']
        assert direct['rtol']==2.5e-13 and direct['atol']==5e-15 and direct['max_step_period_fraction']==1/512
        roots = {(r,x['phi_deg'],x['u_deg'],x['kind'],x['native']['rho']):x
                 for r,c in checks.items() for x in common_roots(c)}
        rows = direct['rows']
        assert len(rows)==len(roots)
        if case4_reference and not rows:
            return note('没有同时通过两种插值复核的截点，无法进行加密根的独立闭合检查。')
        assert rows
        interior = []
        for y in rows:
            x = roots.pop(tuple(y[k] for k in ('ratio','phi_deg','u_deg','kind','rho')))
            assert x['dop_gap_m']==y['old_gap_m'] and y['gap_m']>=0 and 0<=y['delta_turns']<1e-6
            if all(.2<=z['rho']<=.9 for z in (x,x['native'],x['alternate'])):
                interior.append(y)
        assert not roots and (interior or case4_reference)
        worst = max(rows,key=lambda y:y['gap_m'])
        return (g.sub('加密求根后的独立积分')
                +p('上表的闭合误差从初筛点出发。对两种插值均复现的截点，改从每场周期 1024 步求得的原插值根出发，'
                   '用 DOP853 直接积分磁场傅里叶级数，最大步长为一个场周期的 1/512，相对容差 2.5 × 10⁻¹³，绝对容差 5 × 10⁻¹⁵。')
                +p(f'共复核 {len(rows)} 个截点。最大闭合误差为 '+sci(worst['gap_m'],3)
                   +f' m，位于 |ι| = {worst["ratio"]}、ρ ≈ {worst["rho"]:.5f}。'
                   +(f'初筛和两种加密根均在 0.2 ≤ ρ ≤ 0.9 内的 {len(interior)} 个截点中，最大值为 '
                     +sci(max(x['gap_m'] for x in interior),3)+' m。' if interior else '中径没有三次位置均符合条件的截点。')))

    def orbit_checks(detected):
        """Validate the refined roots against the original terminal return map."""
        checks = g.read(data+'orbit_checks.json')
        if case4_reference:
            assert isinstance(checks, dict) and set(checks)<=set(review_ratios), base
            assert all(isinstance(v['rows'], list) for v in checks.values()), base
            checks = {r:v for r,v in checks.items() if v['rows']}
            if not review_ratios:
                return note('本工作点未筛查周期轨道。')
        assert set(checks)=={ratio for ratio in review_ratios if Fraction(ratio) in detected}
        if not checks:
            return note('本次筛查在 |ι| = '+'、'.join(review_ratios)+' 处未检出符合条件的截点，'
                        '这些共振没有可供独立积分和插值复核的轨道。未检出不能排除磁岛存在。')
        def points(values):
            return sorted((a['kind'], *[float(a[k]) for k in ('phi_deg','u_deg','rho','R')]) for a in values)
        table_rows = []
        for ratio in review_ratios:
            winding = Fraction(ratio)/sf['nfp']
            q,k = winding.denominator,winding.numerator
            if ratio not in checks:
                table_rows.append([ratio,q,k,'未检出','—','—','—','—','—'])
                continue
            check = checks[ratio]
            assert check['case']==key and check['ratio']==ratio and check['return_field_periods']==q
            assert check['refined_steps_per_field_period']==refined['steps_per_period'][1]
            rows = check['rows']
            original = records('residues_'+ratio.replace('/','_')+'.csv')
            assert rows and points(rows)==points(original), (base,ratio)
            assert all(int(x['q'])==q and abs(int(x['turns']))==k for x in original)
            measured = max(abs(abs(x['dop_turns'])-k) for x in rows)
            error = max(x['dop_gap_m'] for x in rows)
            counts = []
            for field in ('native','alternate'):
                same = 0
                for x in rows:
                    other = x[field]
                    if other is None:
                        continue
                    assert isclose(other['rho']-float(x['rho']),other['delta_rho'],abs_tol=1e-12)
                    assert abs(other['delta_rho'])<.01 and abs(other['det']-1)<1e-4
                    assert (x['kind']=='O' and 0<other['R']<1) or (x['kind']=='X' and other['R']<0)
                    same += 1
                counts.append(f'{same} / {len(rows)}')
            kinds = '、'.join(sorted(detected[Fraction(ratio)]))
            common = common_roots(check)
            by_type = '、'.join(f'{sum(x["kind"]==t for x in common)} {t}' for t in ('O','X'))
            joint = f'{len(common)} / {len(rows)}（{by_type}）'
            table_rows.append([ratio,q,k,kinds,*counts,joint,sci(error,2),sci(measured,2)])
        return (g.sub('重点共振的同型匹配')
                +p(f'将 |ι|/{sf["nfp"]} 约为最简分数 |k|/q。表中 q 为按场周期折叠后回归所需的场周期数，|k| 为相应极向圈数。'
                   if case4_reference else 'CFQS 每个完整环向圈含两个场周期。在按场周期折叠的截面上，8/15 轨道经 15 个场周期回归，绕极向 4 圈。6/11 轨道经 11 个场周期回归，绕极向 3 圈。')
                +p('对筛查所得截点，直接求和磁场傅里叶级数，用 DOP853 积分 q 个场周期。核对物理空间中的闭合距离和实际极向圈数与 |k| 的差。表中两项误差取各组最大值。')
                +table(['|ι|','场周期 q','极向圈数 |k|','检出类型','原插值','替代插值','同时匹配','闭合误差 (m)','圈数误差'],
                       table_rows,'重点周期轨道的同型匹配与独立积分复核',True)
                +p(f'将每场周期的积分步数从 {tr["steps_per_period"]} 提高到 {refined["steps_per_period"][1]}。在原径向插值和保持离散散度约束的切向三次插值下分别重新求根。'
                    '匹配要求截面、极向射线和 O 或 X 类型相同，且 |Δρ| &lt; 0.01。表中分母为初筛截点数。'
                    '“同时匹配”只统计同一个初筛截点在两种插值下都通过的情况，括号中给出其中 O 型和 X 型的数量。')
                +(refined_closure(checks) if case2_method or case4_reference else '')
                +note('只检出一类周期点、复核未匹配到同型根或筛查未检出周期点，都不足以排除相应磁岛。轨道闭合也不能证明终态已经达到力平衡。'))

    def orbit_tables(desc_roots):
        orbits = []
        detected = {}
        targets = review_ratios if case4_reference else FULL_SCAN
        if not full_review and not method:
            targets = {'b02':('2/5','3/7'), 'b14':('4/9','1/2','4/7')}.get(
                       key, ('2/5','3/7','4/9','1/2','4/7'))
        assert all(str(frac) in targets for frac, _ in residues)
        for frac, filename in residues:
            for row in records(filename):
                if row.get('state','final').lower() != 'final':
                    continue
                kind = row.get('kind') or row.get('type')
                phase = row.get('phi_deg') or row.get('section_deg')
                R = row.get('residue_h4em6') or row.get('R')
                gap = row.get('return_m') or row.get('closure_m')
                assert all([phase,R,gap,row.get('rho')]), (base,filename,row)
                q = int(row['q'])
                assert Fraction(sf['nfp']*abs(int(row['turns'])),q)==frac, (base,filename,row)
                if float(R)>1:
                    kind = '反双曲'
                else:
                    assert (kind=='O' and 0<float(R)<1) or (kind=='X' and float(R)<0), (base,filename,row)
                detected.setdefault(frac,set()).add(kind)
                orbits.append([str(frac),q,kind,f'{float(phase):g}°',f'{float(row["rho"]):.5f}',
                               sci(float(R)),sci(float(gap),2)])
        widths = []
        for row in records('widths_3_7.csv'):
            if row['state'].lower()=='final' and row['level']==str(tr['steps_per_period']):
                widths.append([{'inner':'内支','outer':'外支'}.get(row['branch'],row['branch']),
                               f'{float(row["rho_O"]):.5f}',f'{float(row["width_rho"]):.5f}',f'{float(row["chord_mm"]):.3f}'])
        result = ''
        if orbits:
            result = (p('用一个场周期的返回映射 P 求周期轨道。q 是闭合所需的最少场周期数。若在此期间极向绕转 k 圈，则 |ι| = NFP × |k| / q。Greene 留数 ℛ = [2 − tr D(Pᵠ)] / 4。O 表示椭圆型，X 表示普通双曲型。')
                     +p('在对称截面寻找周期轨道，剔除提前闭合的点，再用两档步长复核留数。同一轨道可有多个截点。表中的 ρ 是截点在参考网格中的位置，不能用它直接推算岛宽、岛面积或对后续分析的影响。')
                     +table(['|ι|','q','类型','截面 φ','ρ','ℛ','闭合误差 (m)'],orbits,'终态周期轨道',True))
            partial = [f'{frac} 仅检出 {next(iter(kinds))} 型点' for frac,kinds in detected.items() if len(kinds)==1]
            absent = [str(frac) for frac in detected if frac in desc_roots and not desc_roots[frac]]
            if absent:
                partial.append('终态检出的 '+'、'.join(absent)+' 周期轨道在 DESC 参考剖面上没有对应的有理面')
            if partial:
                result += note('。'.join(partial)+'。筛查范围有限，未检出某类点不能排除其存在。')
        verify = ''
        if case4_reference or method or (path/'orbit_checks.json').is_file():
            verify = orbit_checks(detected)
            if has('periodic_map') and (orbits or not case4_reference):
                result += (plot('periodic_map','终态庞加莱截面与周期轨道的返回点')
                           +p('符号区分 O 型和 X 型点，颜色区分绕转数。沿已识别的轨道补全各次返回点，同一条轨道可在截面上出现多次。'))
        check = load('half_check.json')
        if check and not (path/'orbit_checks.json').is_file():
            assert check['case']==key and check['ratio']=='1/2' and check['return_field_periods']==4
            rows = check['rows']
            original = records('residues_1_2.csv')
            def points(values):
                return sorted((a['kind'], *[float(a[k]) for k in ('phi_deg','u_deg','rho','R')]) for a in values)
            assert rows and points(rows)==points(original)
            assert all(abs(row['dop_turns']-1)<1e-6 for row in rows)
            checks = []
            for field, title in [('native','原插值'), ('alternate','切向分量改用受约束的三次插值')]:
                matched = [row[field] for row in rows if row[field] is not None]
                change_rho = max((abs(a['delta_rho']) for a in matched), default=None)
                checks.append([title,f'{len(matched)} / {len(rows)}',sci(change_rho)])
            verify = (p(f'对 1/2 周期点另做三项复核。用 DOP853 直接求和磁场傅里叶级数并积分四个场周期，'
                         f'{len(rows)} 个截点均绕极向一圈，最大闭合误差为 {sci(max(row["dop_gap_m"] for row in rows))} m。')
                       +p(f'再将每场周期步数加密至 {check["refined_steps_per_field_period"]} 步，分别用两种保持离散散度约束的径向插值重新找根。'
                          '在相同对称截面和极向射线上，选取与原截点同型、距原位置 |Δρ| < 0.01 的最近根。')
                       +table(['径向重建','同型匹配数 / 原截点数','匹配点最大 |Δρ|'],checks,'1/2 周期点的步长与插值复核',True)
                       +p('以上检查针对给定终态磁场的追踪精度。平衡分辨率和力残差对周期结构的影响仍需另行验证。'))
            unmatched = [f'{a["kind"]} 型点（ρ = {a["rho"]:.5f}，φ = {a["phi_deg"]:g}°）'
                         for a in rows if a['alternate'] is None]
            if unmatched:
                verify += note('改用三次插值后，'+'、'.join(unmatched)+' 未在指定范围内匹配到同型根。'
                               '这些截点对插值选择敏感，不能据此断定对应周期轨道消失。')
        maps = [('periodic_3_7','3/7 周期轨道'),('edge_2_5','2/5 边缘结构'),
                           ('periodic_1_2','1/2 周期轨道'),('periodic_4_9','4/9 周期轨道')]
        if case4_reference:
            maps = [('periodic_'+r.replace('/','_'),r+' 周期轨道') for r in targets if Fraction(r) in detected]
        for name,label in maps:
            result += opt(name,label)
        if widths:
            result += (table(['分支','O 点 ρ','局部全宽 Δρ','全宽 (mm)'],widths,'终态 3/7 磁岛的局部全宽',True)
                     +p('在 φ = 0° 过 O 点的固定 u 射线上，取相邻 X 点流形的两侧首交点，用 R–Z 弦长定义局部全宽。结果取决于平衡网格和磁场插值。'))
        scope = p('本工作点在对称截面上筛查 |ι| = '+'、'.join(targets)+'。'
                  +'只列出通过闭合、最小周期和留数复核的点。空缺不能用来判定磁岛不存在。')
        if case4_reference:
            if not targets:
                return h('islands','终态周期轨道与 Greene 留数'), verify
            scope += p('仅对所列绕转数做了终态筛查。DESC 有理面扫描与终态周期点筛查的范围可不同。')
        if full_review:
            scope += p('短周期轨道的圈数 k 由参考网格极向角 u 绕参考轴连续累计，再用独立积分复核。它与上文绕拟合轴的有限程几何绕转数定义不同。仅比较少数截面的极角，可能在快速绕转时漏计整圈。'
                       '如果计算返回映射导数所需的邻近轨道离开有效插值区，则不判定该点的类型。')
        if '8/15' in targets and sf['mpol'] < 15:
            scope += note(f'|ι| = 8/15 对应的最低阶全环谐波为 (m, n) = (15, 8)，本次 SIESTA 平衡的极向谱只保留到 M = {sf["mpol"]}。'
                          '将 dρ/dφ 用直磁力线角重新分解可出现该谐波，非线性场线映射也可出现相应周期轨道。'
                          '两种现象都不能说明原生磁场谱已解析 m = 15 分量。')
        return h('islands','终态周期轨道与 Greene 留数')+scope+result, verify

    def winding_check():
        traces = records('final_transform.csv')
        if not traces:
            return ''
        good = sum(float(row['finite_winding_accepted']) == 1 for row in traces)
        warning = ''
        if case4_reference and not good:
            warning = note('没有轨迹同时通过全部绕转筛选条件，图中没有可比较的终态绕转数据。'
                           '短周期闭合轨道另行求解，不依赖这些长程样本。')
        return (warning+p(f'在 φ = 0° 截面，围绕拟合磁轴展开几何极角，计算每个完整环向圈的加权绕转数。共 {good} 条轨迹用于对比，横坐标为沿线 ρ 的中位数。')
                +p('仅保留追满全程、返回点留在参考 LCFS 内且角度分支可靠的轨迹。不同角坐标间和前后半程的绕转差均不超过 10⁻⁴，前后半程的 ρ 中位数之差不超过一个径向网格间距。')
                +p('有限程绕转可能锁定到有理数，也会受积分长度影响。磁剪切 ŝ = −(ρ/ι) dι/dρ 仅在 DESC 嵌套磁面上给出。'))

    def step_warning():
        if current:
            changes = len(original['classification_change'])
            if not changes:
                return ''
            return note(f'追踪上限为 8192 个场周期时，每场周期从 512 步加密到 1024 步后，'
                        f'{changes} 条磁力线的终止分类改变。图中采用每场周期 512 步的落点。'
                        +g.link(loc('checks'),'查看长程步长检验','#poincare')+'。')
        if case2_method or case4_reference:
            warning = ''
            for check in (refined,finer):
                ds = check['changes']
                if ds:
                    lo,hi = check['steps_per_period']
                    if case4_reference and len(ds)>6:
                        warning += f'每场周期从 {lo} 步加密到 {hi} 步后，有 {len(ds)} 条轨迹的终止分类改变。'
                        continue
                    rs = '、'.join(f'{d["rho"]:.4f}' for d in ds)
                    warning += f'每场周期 {lo} 步与 {hi} 步相比，{len(ds)} 条磁力线的终止分类改变，起点 ρ₀ 为 {rs}。'
            phase_data = load('phase_check.json')
            phase = None if case4_reference and not phase_data['seeds'] else phase_data['rows'][-1]
            if case4_reference:
                counts = tr['traces']['all']
                if phase is None or counts['survive'] < tr['seeds']/10:
                    warning += (f'基准追踪中仅 {counts["survive"]} / {tr["seeds"]} 条追满，'
                                f'{counts["inner"]} 条到达内侧、{counts["outer"]} 条到达外侧插值界限。'
                                '截面包含提前终止前的落点。不能据此定位撞壁点或确定物理约束时间。')
            if phase is not None and phase['seeds_over_1mm_nearest']:
                warning += (f'中间区域从 1024 步加密到 2048 步后，仍有 {phase["seeds_over_1mm_nearest"]} 个起点的'
                            '长程落点最大最近邻距离超过 1 mm，局部散点形状对步长敏感。')
            return note(warning+'图中为每场周期 512 步的结果。'+g.link(loc('checks'),'查看分区步长检验','#refinement')+'。')
        if not finer or not finer['changes']:
            return ''
        r = [item['rho'] for item in finer['changes']]
        points = f'ρ₀ = {r[0]:.4f}' if len(r)==1 else f'{min(r):.4f} ≤ ρ₀ ≤ {max(r):.4f}'
        return note(f'每场周期从 1024 步加密到 2048 步后，{len(r)} 条磁力线的终止分类改变，起点位于 {points}。'
                    '图中采用每场周期 512 步的落点。这些敏感轨迹不宜用来判定局部岛宽或精确出界位置。'
                    +g.link(loc('checks'),'查看分区步长检验','#refinement')+'。')

    def half_stages(flux):
        """Symmetric 1/2 roots found independently in INIT, RES and FINAL."""
        stages = load('half_stages.json')
        assert stages['method']==ref['method'] and stages['sha256']==ref['sha256']
        assert (stages['ratio'],stages['field_periods'],stages['turns'],stages['steps_per_period'])==('1/2',4,1,1024)
        table_rows = []
        def ray(x):
            return (x['kind'],x['phi_deg'],x['u_deg'])
        groups, gaps, closures = {}, [], []
        outer_ideal = []
        for label,k,_ in STAGES:
            stage = stages['stages'][k]
            assert stage['sha256']==ref['checkpoint_sha256'][k]
            assert 0<len(stage['matched'])<=min(stage['total_native'],stage['total_alternate'])
            for pair in stage['matched']:
                a,b = pair['native'],pair['alternate']
                assert ray(a)==ray(b) and abs(a['rho']-b['rho'])<.01
                assert abs(a['DOP853_turns']-1)<1.e-6
                for z in (a,b):
                    assert z['closure_m']<1e-8 and abs(z['det']-1)<1e-4 and z['min_prior_m']>1e-5
                    assert (z['kind']=='O' and 0<z['R']<1) or (z['kind']=='X' and z['R']<0)
                if a['rho']<=1:
                    assert a['direct_2_gap_m']<1e-8 and a['direct_4_gap_m']<1e-8
                    gaps.append(a['direct_2_gap_m'])
                    closures.append(a['direct_4_gap_m'])
                elif label=='FINAL':
                    outer_ideal.append(a)
                if a['rho']<=1 or label=='FINAL':
                    assert any(z['native']['rho']==a['matched_opposite_rho'] and z['native']['kind']==a['kind']
                               and z['native']['phi_deg']==a['phi_deg'] and z['native']['u_deg']!=a['u_deg']
                               for z in stage['matched'])
                code = (*ray(a),a['rho']>1)
                col = groups.setdefault(code,{})
                assert label not in col
                col[label] = a['rho']
        expected = common_roots(load('orbit_checks.json')['1/2'])
        interior = [col for code,col in groups.items() if not code[-1]]
        assert len(interior)==4 and all(len(col)==3 for col in interior)
        assert sum(x['rho']<=1 for x in expected)==len(interior)
        for x in expected:
            code = (*ray(x),x['native']['rho']>1)
            assert abs(groups[code]['FINAL']-x['native']['rho'])<1e-9
        for (kind,phi,u,outside),col in sorted(groups.items(),key=lambda r:(r[0][-1],r[0][:3])):
            table_rows.append([kind+('（外侧）' if outside else ''),f'{phi:g}°',f'{u:g}°',
                               *[f'{col[label]:.6f}' if label in col else '—' for label,_,_ in STAGES]])
        largest = max(abs(col['FINAL']-col['INIT']) for code,col in groups.items() if not code[-1])
        outer = ''
        if ref['method']=='M2':
            assert len(outer_ideal)==2
            outer = note('参考 LCFS 外，终态的 512 步初筛在 ρ ≈ 1.13209 检出一个 X 型截点。'
                         '在 1024 步下重新搜索，还在相反射线上检出 ρ ≈ 1.06103 的 X 型截点。'
                         '直接积分两个场周期后，两点互相到达，偏差不超过 '+sci(max(z['direct_2_gap_m'] for z in outer_ideal),2)
                         +' m，四个场周期的最大闭合误差为 '+sci(max(z['direct_4_gap_m'] for z in outer_ideal),2)
                         +' m。这两个截点与同一条外侧轨道相符。'
                         '表中破折号表示该阶段未检出通过两种插值复核的同组截点。仅凭检出数变化不能判定轨道产生或消失。')
        return (h('half-stages','1/2 周期点在各阶段的位置')
                +p('对 INIT、RES、FINAL 的磁场分别搜索四个场周期后闭合、极向绕转一圈的轨道。'
                   '每场周期 1024 步，保留两种径向插值都检出的同型截点。表中按截面 φ、参考极角 u 和参考 LCFS 内外分组，列出原插值的 ρ。')
                +table(['类型','φ','u','INIT','RES','FINAL'],table_rows,'三个阶段的 1/2 对称截点位置',True)
                +p('对原插值根用 DOP853 独立积分，限制最大步长为一个场周期的 1/1024。参考 LCFS 内的同型截点在相反射线上成对出现。'
                   '三个阶段中，两个场周期后与对侧同型点的最大距离为 '+sci(max(gaps),2)
                   +' m，四个场周期后与出发点的最大距离为 '+sci(max(closures),2)
                   +' m。每组的两个 O 型截点对应同一条周期轨道，两个 X 型截点也对应同一条周期轨道。')
                +outer
                +p(f'参考 LCFS 内的四个 1/2 截点在初始化时均已检出。对参考 LCFS 内的同组截点，初末态 ρ 的最大绝对差为 {largest:.6f}。'
                   f'参考 LCFS 上 Bₙ/|B| 的面积加权均方根从 {float(flux["INIT"]):.5%} 变为 {float(flux["FINAL"]):.5%}。')
                +p('三次搜索分别进行。位置相近不能证明各阶段之间的轨道连续演化。参考边界法向场受磁面位移影响，'
                    '还需考虑自由边界重建、未独立传入的 DESC 面电流与剩余力残差。'))

    def topology():
        scan = optimized['scan'] if method else series.scan[j]
        roots = {Fraction(label):values for label,values in scan['roots'].items()}
        if case4_reference:
            roots.update({Fraction(k):v for name in ('extra_roots','high_roots') for k,v in scan[name].items()})
        wout = {Fraction(label[6:].replace('_','/')):values
                for label,values in load('normal_checks.json').items()
                if re.fullmatch(r'roots_\d+_\d+',label)}
        def locations_for(values):
            return '，'.join(f'{frac} 位于 ρ ≈ '+'、'.join(f'{v:.5f}' for v in radii)
                            for frac,radii in sorted(values.items()) if radii)
        found = locations_for(roots)
        locations = p('在 DESC 参考平衡的有理面扫描中，'+found+'。') if found else ''
        if full_review and not found and (roots or not case4_reference):
            locations = p('本点的'+g.link(method or series.desc,'DESC 有理面扫描','#series-rational' if current else '#rational')
                          +'中，|ι| = '+'、'.join(scan['roots'])+' 均未记录到交点。')
        if current:
            locations += p(g.link(series.desc,'对照七个平衡的旋转变换剖面','#series-rational')
                           +'。中间区域也经过 8/15 和 6/11，终态周期点见'+g.link(series.root,'电流扫描对照','#islands')+'。')
        if method:
            middle = {Fraction(k):v for k,v in optimized['checks']['mid_crossings'].items()}
            locations += p('在优化平衡的中间区域（0.2 ≤ ρ ≤ 0.9），'+locations_for(middle)+'。'
                           +g.link(method,'查看优化平衡的旋转变换与有理面扫描','#rational')+'。')
        first = float(records('transform_ref.csv')[1]['reference_rho'])
        near_axis = {frac for frac,values in (*roots.items(),*wout.items()) if any(v<first for v in values)}
        extra = locations_for({frac:values for frac,values in wout.items()
                               if full_review or frac not in roots or frac in near_axis})
        if extra:
            locations += p('对导出 WOUT 的 |ι| 按 s = ρ² 作三次样条插值，得到 '+extra+'。')
        if near_axis:
            locations += p(f'磁轴和 WOUT 第一个非轴全网格面（ρ = {first:.5f}）之间的共振位置对径向采样敏感。')
        if case4_reference:
            locations += p('本次筛查以 |ι| 表示绕转数。以完整环向一圈定义环向模数，'
                           '2/3 对应 (m, |n|) = (3, 2) 及其倍频 (6, 4) 等，4/5 对应 (5, 4) 及其倍频。'
                           '周期轨道的绕转数不能单独确定主导谐波。')
            if key in ('b02','b04'):
                ref_rho = roots[Fraction(2,5)][0]
                grid_rho = wout[Fraction(2,5)][0]
                locations += p(f'近轴 2/5 交点在 DESC 中位于 ρ = {ref_rho:.6f}，WOUT 样条给出 {grid_rho:.6f}，'
                               f'相差 {abs(ref_rho-grid_rho):.6f}。这一差异在 SIESTA 迭代前已经存在。'
                               'WOUT 径向网格在 s 上等距，近轴处相邻全网格面的 ρ 间距较大。')
            if key=='b02':
                points = common_roots(load('orbit_checks.json')['4/9'])
                for lo,hi in [(0,.2),(.2,.9)]:
                    assert {pt['kind'] for pt in points
                            if all(lo<=pnt['rho']<hi for pnt in (pt,pt['native'],pt['alternate']))}=={'O','X'}
                assert not wout[Fraction(4,9)] and not roots.get(Fraction(4,9),[])
                locations += p('本点的参考 |ι| 峰值约为 0.444386，低于 4/9 约 0.000058。'
                               '参考剖面没有跨过 4/9，终态却在近轴和中径都检出 4/9 的 O、X 型截点。'
                               '下表给出各截面的位置和复核结果。')
        locations += p('参考有理面提供追踪线索。终态是否存在磁岛，还需检查该磁场的返回点和周期轨道。')
        periodic, verify = orbit_tables(roots)
        if case4_reference and (path/'supplement.json').is_file():
            extra = load('supplement.json')
            assert extra['sha256']==ref['final_checkpoint_sha256'] and extra['case']==key
            expected = {str(Fraction(k)):v for family in ('roots','extra_roots','high_roots')
                        for k,v in scan[family].items() if v and str(Fraction(k)) not in review_ratios}
            assert extra['DESC_roots']==expected
            assert set(extra['checks'])<=set(expected)==set(extra['scan_half_256_512'])
            refined_rows = extra['refined']
            ext_rows = []
            for ratio in sorted(expected,key=Fraction):
                data_rows = extra['checks'].get(ratio,{'rows':[]})
                rows = data_rows['rows']
                n = len(extra['scan_half_256_512'][ratio])
                periods = Fraction(ratio)/sf['nfp']
                assert len(rows)==n
                if rows:
                    assert data_rows['return_field_periods']==periods.denominator
                    assert data_rows['turns']==periods.numerator
                pts = common_roots(data_rows)
                direct = [i for i in refined_rows if i['ratio']==ratio]
                assert len(pts)==len(direct)
                assert {(i['phi_deg'],i['u_deg'],i['kind'],i['rho']) for i in direct} == {
                    (i['phi_deg'],i['u_deg'],i['kind'],i['native']['rho']) for i in pts}
                assert all(i['delta_turns']<1e-6 for i in direct)
                detail = '，'.join(f'{v["kind"]} {v["native"]["rho"]:.5f}' for v in pts)
                ext_rows.append([ratio,'、'.join(f'{v:.5f}' for v in expected[ratio]),periods.denominator,
                                 n,len(pts),detail or '—',
                                 sci(max(i['gap_m'] for i in direct),2) if direct else '—'])
            if ext_rows:
                periodic += (g.sub('DESC 有理面补查')
                    +p('对参考平衡实际跨过、未列入统一筛查的绕转数另作搜索。判据与上表相同，补查点不叠加到统一筛查图。'
                       '表中 ρ 为 1024 步原插值根在对称截面上的位置。闭合误差由加密根出发，用 DOP853 独立积分。')
                    +table(['|ι|','DESC 交点 ρ','场周期数','初筛','两种插值均匹配','类型与终态截点 ρ','最大闭合误差 (m)'],
                           ext_rows,'参考交点与终态返回映射的补充检查',True))
                if any(Fraction(x).denominator>sf['mpol'] for x in expected):
                    periodic += note('补查含有 m 超过本次原生磁场极向谱截断的绕转数。可以研究离散磁场的周期轨道，'
                                    '对应谐波的解析程度仍需提高平衡的谱分辨率后再判断。')
        scans = gallery([('section_'+str(i),'φ = '+f'{val:g}°') for i,val in enumerate(tr['phi_deg'])],' cuts')
        if not scans:
            scans = plot('final_poincare','终态庞加莱截面')
        winding = opt('transform','终态有限程绕转和参考旋转变换')
        axis = records('final_axis.csv')
        axis_text = ''
        if axis and 'dR_m' in axis[0] and 'dZ_m' in axis[0]:
            offsets = [1e3*hypot(float(r['dR_m']),float(r['dZ_m'])) for r in axis]
            detail = ''
            if 'sensitivity_m' in axis[0]:
                sensitivity = max(float(r['sensitivity_m']) for r in axis)*1e3
                detail = f'改变拟合范围带来的最大变化约为 {sensitivity:.3f} mm。'
                if sensitivity>=max(offsets):
                    detail += '拟合敏感度已达到或超过估计的最大偏移，不能据此确认磁轴位移。'
            axis_text = p(f'由局部返回映射拟合得到的轴线在 {len(axis)} 个环向采样位置中，相对参考磁轴的最大偏移约为 {max(offsets):.3f} mm。'+detail)
            if (method or current or case4_reference) and ref.get('fit_window')==[3,6]:
                axis_text += p('默认近轴拟合未通过固定点残差检查。此处改用距参考轴 3 至 6 个径向网格间距内的数据作三次拟合，'
                               '并用另外四组区间和拟合阶数估计敏感度。周期轨道的搜索与庞加莱落点的积分均独立于拟合轴。')
            elif full_review and ref.get('fit_window') and ref['fit_window']!=[1.5,4]:
                lo,hi = ref['fit_window']
                axis_text += p(f'本点采用距参考轴 {lo:g} 至 {hi:g} 个径向网格间距内的数据拟合。'
                               '庞加莱落点和周期轨道直接由终态磁场积分得到。')
            if 'axis_crosscheck' in ref:
                trials = ref['axis_crosscheck']['values']
                assert [x['steps'] for x in trials]==[512,1024]
                assert all(x['closure_m']<1e-8 and 0<x['residue']<1 and abs(x['det']-1)<1e-4 for x in trials)
                test = trials[-1]
                axis_text += p(f'用每场周期 512 步和 1024 步独立求解单场周期返回映射。在 φ = 0°、ρ ≈ {test["seed_rho"]:.5f} 的相同位置附近，'
                               f'两次均检出椭圆型固定点。按 1024 步结果，在含首尾的 65 个环向截面上，'
                               f'这条周期轨道与拟合轴的最大间距为 {1e3*test["max_separation_from_fit_m"]:.3f} mm。')
            elif method:
                search = load('axis_search.json')
                candidates = search['results_by_steps']
                assert all(len(candidates[str(n)])==2 and all(x['residue']<0 for x in candidates[str(n)]) for n in (512,1024))
                axis_text += note('在 φ = 0° 的两条对称射线上，从首个半网格到 ρ &lt; 0.23 搜索单场周期固定点。'
                                  '每场周期 512 和 1024 步均得到两个闭合候选点，留数均为负，未独立确认拟合轴处的椭圆型固定点。'
                                  '因此只把拟合轴用作位置标记与几何绕转数的参考，近轴结果需谨慎解读。'
                                  '庞加莱落点和周期轨道直接由终态磁场积分得到。')
            elif (path/'axis_search.json').is_file():
                axis_text += note('近轴搜索未独立确认拟合轴处的椭圆型固定点。拟合轴用于标示位置和估计几何绕转数，近轴结果需谨慎解读。')
            if series.case=='Case1' and key=='b10':
                axis_text += note('本工作点在距参考磁轴 1.5 至 4 个径向网格间距内的局部拟合未通过固定点残差检查。'
                                  '图中改用 3 至 6 个网格间距内的三次拟合，并用另六组拟合估计敏感度。'
                                  '拟合轴用于标示位置和估计绕转数。庞加莱落点及周期轨道直接由终态磁场积分得到。')
        flux = next((r for r in records('normal_rms.csv') if abs(float(r['rho_ref'])-1)<1e-9),None)
        bn = ''
        if flux:
            bn = (h('spectrum','参考面法向场的径向与角向分布')
                 +p(f'取参考面的单位外法线 n，计算 Bₙ = B·n。终态在参考 LCFS 上的 Bₙ/|B| 面积加权均方根为 {float(flux["FINAL"]):.5%}。参考面的法向场包含磁面几何位移的影响。')
                 +opt('normal','参考面法向磁场与径向分布'))
            if (path/'radial_harmonics.csv').exists():
                bn += p('将 dρ/dφ = (B·∇ρ)/(B·∇φ) 在参考直磁力线角 θ* = u + λ 下分解，使用相位 mθ* − nφ 并包含角度变换的雅可比。n 按全环计，实谐波幅值为复系数模的两倍。径向谱用于定位可能影响共振的分量，不能直接换算为岛宽。')
        exits = load('exit_check.json')
        exit_text = ''
        if exits:
            exit_text = p(f'边缘另布置 {exits["n_seeds"]:,} 个起点，正反各追踪 {exits["max_field_periods_per_direction"]} 个场周期，其中 {exits["both_no_exit"]:,} 个起点双向均追满上限。')
        if case4_reference and exits.get('inner_exits'):
            a,b = exits['inner_exits']
            c,d = exits['outer_exits']
            assert a+c==exits['forward_exit'] and b+d==exits['reverse_exit']
            exit_text += p(f'沿正、反方向到达内侧插值界限的起点分别为 {a}、{b} 个，到达外侧的分别为 {c}、{d} 个。')
        rate = tr['traces']['all']
        intro = (sampling+g.link(loc('checks'),'查看追踪长度与步长检验','#poincare')+'。' if extended else
                 f'终态共追踪 {rate["seeds"]} 条磁力线，{rate["survive"]} 条达到 {tr["periods"]} 个场周期的上限。'
                 +g.link(loc('checks'),'积分与插值检查','#tracking')+' 给出分区计数与步长敏感性。')
        surfaces = [('iota','旋转变换与共振')]
        if bn:
            surfaces.append(('spectrum','法向场与径向谱'))
        trace_note = ''
        cut_note = ''
        if extended:
            trace_note = (p('有限程绕转与近轴统计使用相同起点，追踪上限为 512 个场周期。') if current else
                          p(f'有限程绕转和磁轴附近的追踪统计沿用独立的基准样本，共 {tr["seeds"]} 个起点，最长 {tr["periods"]} 个场周期。'))
            cut_note = p(('' if current else '在 φ = 90° 的截面上可见内侧的五岛结构。')+
                         '下方展开图与周期轨道图的底图使用同一组长程落点。')
        return (g.io_index(('输入与计算',[('tracing','终态磁场与追踪范围')]),
                           ('磁面诊断',surfaces),
                           ('庞加莱图',[('cuts','环向截面与展开图'),('escape','磁轴与出界'),('islands','周期轨道与留数'),*([('half-stages','1/2 周期点的阶段对照')] if case2_method else [])]),
                           ('数值核验',[('orbit-checks','周期点复核')] if verify else []))
                +h('tracing','终态磁场与追踪范围')
                +p('本页从'+g.link(loc(''),'纯理想段末态 FINAL','#summary')+f' 的磁场出发。{stop}。'+intro)
                +p(f'半网格可插值范围为 {tr["half_grid_support"][0]:.6g} ≤ ρ ≤ {tr["half_grid_support"][1]:.6g}，计算壁位于 ρ = {wall_rho:.6g}。'
                    +'磁力线离开插值范围时停止追踪。出界不能确定实际撞壁位置，追满有限圈数也不能证明磁面闭合。')
                +h('iota','旋转变换剖面与共振位置')
                +trace_note
                +p(f'DESC 在 0.2 ≤ ρ ≤ 0.9 内的 |ι| 范围为 {scan["min_mid"]:.5f} 至 {scan["max_mid"]:.5f}。DESC 和 WOUT 的极角方向相反，这里比较旋转变换的绝对值。')
                +locations+winding_check()+winding
                +bn
                +h('cuts','终态庞加莱图与参考网格展开图')
                +cut_note
                +step_warning()
                +p('实线标出参考 LCFS。计算边界与真空室的关系见'+g.link(loc(''),'真空室与计算壁','#vessel')+'。点击图片可查看大图。')
                +scans+opt('poincare_rho_u','φ = 0° · 终态在参考网格坐标上的返回点')
                +h('escape','拟合磁轴与磁力线出界')
                +axis_text+opt('axis_retention','终态磁轴与追踪范围')
                +opt('exit_map','双向首次离开磁场插值区的时间')+exit_text
                +periodic
                +(half_stages(flux) if case2_method else '')
                +(h('orbit-checks','周期点的积分与插值复核')+verify if verify else ''))

    def phase_checks():
        phase = load('phase_check.json')
        assert phase['sha256']==ref['final_checkpoint_sha256']
        if case4_reference:
            assert phase.get('case',key)==key and phase.get('case_series',series.case)==series.case, base
            assert isinstance(phase['seeds'],int) and phase['seeds']>=0, base
            if not phase['seeds']:
                assert phase['periods']==tr['periods']==512
                assert all(not v['seeds_over_1mm_nearest'] for v in phase['rows'])
                return note('中间区域没有在三档步长下均追满 512 个场周期的起点，无法比较同序及最近邻距离。')
        else:
            assert phase['method']==ref['method']
        assert phase['periods']==tr['periods']==512 and len(phase['rows'])==2
        rows = []
        for v,diagnostic in zip(phase['rows'],(refined,finer)):
            assert v['steps']==diagnostic['steps_per_period']
            if case4_reference:
                assert 0<=v['seeds_over_1mm_nearest']<=phase['seeds']<=diagnostic['middle']['complete_both']
            # A two-resolution sample can include seeds missing at the third resolution.
            if not case4_reference or phase['seeds']==diagnostic['middle']['complete_both']:
                assert isclose(v['ordered']['p95'],diagnostic['middle']['complete_crossings_m']['p95'])
            assert v['nearest']['n']==2*v['ordered']['n']==2*phase['seeds']*phase['periods']
            rows.append([' → '.join(map(str,v['steps'])),sci(1000*v['ordered']['p95'],2),
                         sci(1000*v['nearest']['p95'],2),sci(1000*v['nearest']['max'],2),
                         f'{v["seeds_over_1mm_nearest"]} / {phase["seeds"]}'])
        return (g.sub('中间区域的同序落点与最近邻距离')
                +p(f'选取 0.2 ≤ ρ₀ ≤ 0.9 内三档步长均追满 512 个场周期的 {phase["seeds"]} 个起点。'
                   '在 φ = 0° 截面，同序距离比较同一起点第 j 次返回的位置。最近邻距离允许返回次序不同，'
                   '在另一档步长下寻找同一起点的最近落点，两个方向的距离合并统计。')
                +table(['每场周期步数','同序 P95 (mm)','最近邻 P95 (mm)','最近邻最大值 (mm)','最大值超过 1 mm 的起点'],
                       rows,'三档步长下的长程落点距离',True)
                +p('最近邻统计可降低长程相位偏差的影响，但受落点采样密度影响，也不要求逐点一一对应。'
                   '两种距离都不足以确定岛宽或证明数值平衡已收敛。'))

    def refinement():
        if not finer:
            return ''
        rows = []
        for label,k in [('ρ₀ < 0.2','core'),('0.2 ≤ ρ₀ ≤ 0.9','middle'),('0.9 < ρ₀ ≤ 1','edge'),('ρ₀ > 1','outside'),('全部','all')]:
            d = finer[k]
            assert finer['groups'][k][2] == tr['traces'][k]['seeds']
            rows.append([label, finer['groups'][k][2], d['complete_both'], d['status_disagreements'],
                         *[f'{1000*d["common_crossings_m"][q]:.4g}' for q in ('median','p95','p99')]])
        return (h('refinement','基准追踪 · 每场周期 1024 与 2048 步对照' if extended else '每场周期 1024 与 2048 步的长程对照')
                +p(f'保持终态磁场、插值、起点及追踪长度不变。每场周期 2048 步时有 {finer["complete_count_2048"]} 条磁力线追满 {tr["periods"]} 个场周期。'
                   '按起始 ρ₀ 分区，统计两次均记录到的 φ = 0° 同序落点在 R–Z 平面内的距离。')
                +table(['起点范围','总数','均追满','分类改变','中位数 (mm)','P95 (mm)','P99 (mm)'],rows,'长程落点对步长的敏感性',True)
                +p('P95 与 P99 分别为第 95 和第 99 百分位。即使追满总数相同，具体轨迹的出界状态也可能不同。'
                   '长程相位差可以放大落点距离，不能把该距离解释为磁岛宽度。')
                +(phase_checks() if case2_method or case4_reference else ''))

    def poincare_checks():
        if not extended:
            return ''
        if current:
            cuts = {float(k):v['all'] for k,v in original['common_crossings_m'].items()}
            assert sorted(cuts)==tr['phi_deg']
            rows = [[f'{angle:g}°',f'{v["n"]:,}',*[f'{1000*v[q]:.4g}' for q in ('median','p95','maximum')]]
                    for angle,v in sorted(cuts.items())]
            return (h('poincare','庞加莱图的追踪长度与步长')
                    +p(sampling+f'在相同步长下，前 512 个场周期的落点与基准追踪完全一致。'
                       f'延长追踪后，{len(original["old_vs_new_changes"])} 条磁力线的终止分类改变。')
                    +p(f'保持 8192 个场周期的上限，每场周期加密至 1024 步，'
                       f'{original["complete1024"]} 条追满，{len(original["classification_change"])} 条的终止分类与原步长不同。'
                       '按起点和场周期配对，统计两次均记录的同序落点在 R–Z 平面上的距离。')
                    +table(['截面 φ','落点对数','中位数 (mm)','P95 (mm)','最大值 (mm)'],rows,
                           '8192 个场周期内两种积分步长的同序落点偏差',True)
                    +p('落点间距包含长程相位积累。终止分类一致仍可能出现局部偏差，判断周期结构还需结合'
                       +g.link(loc('topology'),'周期点的独立积分和插值复核','#orbit-checks')+'。'))
        turns = [row['T_mean'] for row in length['direct512']]
        assert len(turns)==len(alternate['trapped'])==5
        cuts = original['common_crossings_m']
        delta = max(v['target_only']['maximum'] for v in cuts.values())
        worst = max(v['all']['maximum'] for v in cuts.values())
        return (h('poincare','庞加莱图的追踪长度与步长')
                +p(sampling+f'在原有 {original["seeds"]} 个起点的基础上，内外两条岛链各增加 {extra["seeds_in_target_region"]} 个起点。')
                +plot('poincare_length','固定原有起点和积分步长，对比 512 与 8192 个场周期')
                +p('上排为 φ = 90° 的局部截面，下排为 φ = 0° 的参考网格局部。两次追踪在前 512 个场周期的落点完全一致。'
                   '内侧 |ι| = 2/5 的 O 点轨道经过 5 个场周期闭合，附近磁力线绕岛心一周需要更长时间。'
                   f'对 5 条岛内轨迹每隔 5 个场周期采样，测得绕岛周期约为 {min(turns):.0f} 至 {max(turns):.0f} 个场周期。'
                   '因此短程截面只显示部分弧线。更换径向插值后，这 5 条轨迹仍绕岛心运动。')
                +p(f'将每场周期的积分步数从 512 加密到 1024 后，{num} 条轨迹的终止分类均未改变。'
                   f'在原有起点中，0.2 ≤ ρ₀ ≤ 0.5 的 {length["seeds"]} 条轨迹在五个截面的同序落点最大偏差为 {delta*1e6:.2f} μm。'
                   f'少数边缘轨迹对长程相位敏感，最大偏差达 {worst*1e3:.0f} mm。这个距离不能用于估算岛宽。'))

    def checks():
        counts = tr['traces']
        rows = []
        for label,k in [('ρ₀ < 0.2','core'),('0.2 ≤ ρ₀ ≤ 0.9','middle'),('0.9 < ρ₀ ≤ 1','edge'),('ρ₀ > 1','outside'),('全部','all')]:
            if k in counts:
                q = counts[k]
                rows.append([label, q['seeds'], q['survive'], q['inner'], q['outer'],
                             q['seeds']-q['survive']-q['inner']-q['outer']])
        sensitivity = []
        if tr.get('long_step_halving'):
            v = tr['long_step_halving']['all']
            sensitivity.append([f'每场周期 {tr["steps_per_period"]//2} 与 {tr["steps_per_period"]} 步',
                                f'终止分类改变 {v["status_disagreements"]} 条，同序落点距离的第 95 百分位为 {sci(v["common_crossings_m"]["p95"])} m'])
        v = refined['all']
        fine = v['common_crossings_m']
        coarse_steps,fine_steps = refined['steps_per_period']
        sensitivity.append([f'每场周期 {coarse_steps} 与 {fine_steps} 步',
                            f'终止分类改变 {v["status_disagreements"]} 条。同序落点距离的第 95 和第 99 百分位分别为 {sci(fine["p95"])} m 和 {sci(fine["p99"])} m，最大为 {sci(fine["maximum"])} m'])
        changes = refined['changes']
        where = '、'.join(f'ρ₀ = {c["rho"]:.5f}' for c in changes)
        detail = (f'发生变化的起点为 {where}。' if changes else '两档步长下所有起点的终止分类一致。')
        if case4_reference and len(changes)>6:
            detail = '各起点的半径、角度与终止状态见数据页的步长对照文件。'
        if tr.get('step_checks'):
            last = tr['step_checks'][-1]
            sensitivity.append(['正反各四个场周期','回程误差的第 99 百分位为 '+sci(last['checks']['all']['roundtrip_error_m']['p99'])+' m'])
            body,edge = [sci(last['flux_map_'+k][-1]['relative_defect']['p95']) for k in ('body','edge')]
            sensitivity.append(['单周期磁通面积相对误差',f'第 95 百分位在主体区为 {body}，边缘为 {edge}'])
        if tr.get('independent_DOP853_m'):
            dop = tr['independent_DOP853_m']
            sensitivity.append(['DOP853 独立积分',f'{dop["n"]} 个起点的单周期最大偏差为 {sci(dop["maximum"])} m'])
        if case4_reference and 'independent_DOP853_trials' in tr:
            trials = tr['independent_DOP853_trials']
            out = [r for r in trials if r['rk4_code']!=0]
            assert len(trials)==len(out)+tr['independent_DOP853_m']['n']
            assert all((r['dop853']=='complete')==(r['rk4_code']==0) for r in trials)
            if out:
                sensitivity.append(['单周期样本范围',f'原定 {len(trials)} 条轨迹中，'
                   +f'{len(out)} 条在两种积分下均触及插值界限，起点 ρ₀ 为 '
                   +'、'.join(f'{r["rho"]:.5f}' for r in out)+'。仅对两者均追满一个场周期的样本计算终点偏差。'])
        if tr.get('interpolation_test',{}).get('long'):
            v = tr['interpolation_test']['long']['all']
            sensitivity.append(['另一种保散度径向插值',f'终止分类改变 {v["status_disagreements"]} 条，同序落点距离的第 95 百分位为 {sci(v["common_crossings_m"]["p95"])} m'])
        if load('exit_check.json'):
            x = load('exit_check.json')
            sensitivity.append(['边缘双向首次出界时间',f'每场周期 {x["steps_per_field_period"]} 与 {x["refined_steps"]} 步对照，'
                    +f'{2*x["n_sample"]:,} 次方向检查中有 {x["check_disagreements_both_directions"]} 次分类变化'])
        mode = '的计算壁延伸至调整后的真空室'
        wall_check = ''
        if vessel.get('wall_error_m') is not None:
            wall_check = f'几何核验记录的壁面偏差为 {sci(vessel["wall_error_m"])} m。'
        source = p('本工作点'+mode+'。'+wall_check+'真空室原始数据的 SHA-256 前 16 位为 <code>'+escape(vessel['source_sha256'][:16])+'</code>。')
        near_axis = axis_current_check()
        tests = [('build','程序与数值设置')]
        if near_axis:
            tests.append(('axis-current','近轴电流转换'))
        integration = [('tracking','积分与插值')]
        if finer:
            integration.append(('refinement','步长加密'))
        if extended:
            integration.append(('poincare','庞加莱图的追踪长度'))
        return (g.io_index(('输入',tests),('平衡计算',[('resolution','几何与力残差')]),
                           ('磁力线追踪',integration),('结论',[('limits','适用范围')]))
                +p('磁场重建、平衡迭代和磁力线追踪的误差来源不同。先核实输入和求解精度，再用本工作点的终态磁场检验追踪结果。')
                +build_notes()+near_axis
                +h('resolution','计算壁几何与终态力残差')
                +source
                +p(f'终态 F² 为 {sci(fin["fsq"])}，设定容差为 {sci(fin["ftol"],1)}。'+g.link(loc('balance'),'检查残差所在区域','#history')+'。')
                +opt('controls','平衡网格与电阻参数对照')
                +h('tracking',f'基准追踪 · {tr["seeds"]} 个起点，{tr["periods"]} 个场周期' if extended else '终态磁力线追踪')
                +p(f'以几何环向角 φ 为自变量，使用雅可比加权的逆变磁场分量求 dρ/dφ 和 du/dφ。按离散散度约束在半网格间重建径向磁通。'
                   +f'每场周期用 RK4 积分 {tr["steps_per_period"]} 步，单步为 {tr["step_deg"]:.8g}°。最长追踪 {tr["periods"]} 个场周期，合 {tr["periods"]/sf["nfp"]:g} 个完整环向圈。')
                +table(['起点范围','总数','追满','内侧出界','外侧出界','其他终止'],rows,'终态追踪计数',True)
                +(table(['验证项目','结果'],sensitivity,'磁力线追踪误差') if sensitivity else '')
                +p(f'按每场周期 {coarse_steps}、{fine_steps} 步将同一组起点各追踪至多 {tr["periods"]} 个场周期，比较 φ = 0° 上两次均有记录的同序落点。'+detail+'径向插值方式也会影响结果，整体统计量不能保证每一条轨迹的长程精度。')
                +refinement()+poincare_checks()
                +h('limits','适用范围')
                +p('改变步长主要检查积分误差。长程落点差还包含相位积累，磁力线追踪不能消除初始体电流投影、面电流处理和有限分辨率的影响。')
                +note('岛宽和终态磁面需要独立的平衡网格收敛检验。'+
                      ('扫描点之间的差异还包含线圈电流与边界几何的变化。' if current else '离散工作点的结果不能直接用于判断连续升压过程。')))

    def files():
        groups = [
            ('输入','inputs','参考平衡、线圈与真空室',[
                ('reference.json','参考平衡、线圈电流与程序校验值'),('mgrid_input.dat','外场网格参数'),
                ('vacuum_vessel.txt','原始真空室傅里叶系数'),('vessel_full.dat','调整后的 SIESTA 真空室输入'),
                ('vessel.json','真空室来源与计算壁核验'),('tf_clearance.json','TF 中心线极值与位置')]),
            ('计算','settings','运行参数与程序设置',[
                ('initial.jcf','初始化'),('resist.jcf','电阻段'),('ideal.jcf','纯理想段'),
                ('numerics.patch','本算例两项数值修改'),('fine.jcf','加密初始化'),
                ('fine6.jcf','加密电阻段'),('eta3.jcf','三倍初始电阻')]),
            ('计算','field','迭代与力平衡',[
                ('iteration.csv','逐步能量与误差'),('force_history.csv','电阻前后 F²'),('force.json','主算例三阶段'),
                ('force_radial.csv','各层残差贡献'),('radial96.csv','共同离散下的力分量'),
                ('force96.json','分区残差'),('controls.json','检查点对照')]),
            ('后处理','profiles','积分量与径向剖面',[
                ('summary.json','壳平均和体积积分'),('pressure.csv','压强及导数'),('current.csv','电流剖面'),
                ('transform_ref.csv','参考旋转变换与磁剪切'),('normal_rms.csv','参考面法向场'),
                ('radial_harmonics.csv','径向谐波'),('normal_checks.json','法向场验证')]),
            ('后处理','lines','终态轨迹与出界统计',[
                ('final_tracing.json','基准追踪的 309 个起点与 512 个场周期统计' if extended else '终态轨迹收敛检查'),
                ('final_axis.csv','拟合磁轴'),('final_transform.csv','绕拟合磁轴的几何角绕转'),
                ('final_winding.csv','参考网格角绕转'),('exit_map.csv.gz','双向首次出界时间'),('exit_by_radius.csv','分层计数')]),
            ('后处理','islands','周期轨道与留数',[
                *((name, f'{frac} 留数') for frac,name in residues),('widths_3_7.csv','3/7 局部全宽')]),
            ('数值核验','tracking','积分步长与追踪长度',[
                ('step_1024.json','基准追踪步长减半复核' if extended else '步长减半的全程复核'),
                ('step_2048.json','基准追踪每场周期 1024 与 2048 步的分区对照' if extended else '每场周期 1024 与 2048 步的长程分区对照'),
                ('step_check_8192.json','庞加莱图的追踪长度与 8192 个场周期步长检验' if current else '庞加莱图的加密起点与 8192 个场周期步长检验'),
                ('length_check.json','内侧岛链的追踪长度与绕岛周期'),('exit_check.json','出界图复核')]),
            ('数值核验','matching','磁轴、周期点与插值',[
                ('axis_search.json','对称截面上的单场周期固定点搜索与拟合轴核对'),
                ('final_residues.csv','终态留数复核'),('half_check.json','1/2 周期点独立积分和插值复核'),
                ('orbit_checks.json','重点周期轨道的独立积分和插值复核'),
                ('phase_check.json','长程落点的同序与双向最近邻距离'),
                ('half_stages.json','三个阶段的 1/2 周期点、留数与插值复核'),
                ('dop_refined_check.json','两种插值均匹配的截点在加密求根后的独立积分复核'),
                ('supplement.json','DESC 有理面补查及独立积分'),
                ('alternate_check.json','岛内轨迹的径向插值复核')])]
        names = {f.name for f in path.iterdir() if f.is_file() and not f.name.startswith('.')}
        missing = names - {name for _,_,_,xs in groups for name,_ in xs}
        assert not missing, ('Files need labels or removal',base,missing)
        links, entries = {}, []
        for category,slug,title,rows in groups:
            files = [download(name,desc)+'　<code>'+escape(name)+'</code>' for name,desc in rows if name in names]
            if files:
                links.setdefault(category,[]).append((slug,title))
                entries.append(h(slug,title)+g.items(*files))
        return (g.io_index(*links.items())
                +p('各表保留原始精度。长度使用 m 或表头注明的 mm，压强为 Pa，电流密度为 A/m²。角度、状态与积分上限见各字段。缺失值表示没有对应采样。')
                +note('网页提供运行参数与诊断数据。HDF5 参考平衡、WOUT、MGRID、完整检查点和逐条落点保留在计算服务器。仅下载参数文件无法独立重跑。')
                +''.join(entries))

    functions = [home,balance,profiles,topology,checks,files]
    for i,((slug,title),fn) in enumerate(zip(PAGES,functions)):
        g.prefix = '../' * len(loc(slug).split('/'))
        if i+1<len(PAGES):
            more = g.link(loc(PAGES[i+1][0]),'下一节 · '+PAGES[i+1][1]+' →')
        elif method and method==first_method:
            more = g.link(second_method,'下一节 · '+g.TITLES[second_method]+' →')
        elif case2_method:
            more = g.link(g.TRANSITION2,'下一节 · '+g.TITLES[g.TRANSITION2]+' →')
        elif method:
            more = g.link(series.case,'返回 '+series.case)
        else:
            more = g.link(series.root,'返回工作点索引')
        heading = g.TITLES[base]+(' · '+title if slug else '') if method else 'SIESTA · '+beta+' · '+title
        if current:
            heading = f'SIESTA · {series.points[key]} kA · {key} · {title}'
        g.render(loc(slug),heading,lambda:nav(slug)+fn(),more)
    return vessel['source_sha256'], coeffs
