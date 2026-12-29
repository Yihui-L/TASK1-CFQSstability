"""Case1 fixed-pressure scan. Keep the existing b14 reference at its own URL."""
from math import isclose

from siesta import PAGES, FULL_SCAN, common_roots, pct, render_case, sci


REFERENCE = 'x0000'
CURRENT = '|I<sub>Redl</sub>|<br>kA'


class CurrentScan:
    """Bind each SIESTA run to the same column as the adjacent DESC analysis."""
    case = 'Case1'
    methods = {}

    def __init__(self, g):
        self.root, self.desc = g.CURRENT_ISLANDS, g.BOOTSTRAP
        self.reference = g.I+'/b14'
        source = g.read(self.desc+'/bootstrap.json')
        self.currents = {v['case']:v for v in source['rows']}
        meta, self.parameters, self.coils, self.scan = (
            g.read(self.desc+'/series/'+name+'.json') for name in ('meta','table1','table2','scan'))
        assert list(self.currents)==meta['keys'] and REFERENCE in self.currents
        self.points = dict(zip(meta['keys'],meta['labels']))
        self.colors = dict(zip(meta['keys'],meta['colors']))
        assert len(self.points)==len(self.colors)==len(self.currents)==7
        self.runs = [key for key in self.points if key!=REFERENCE]
        stored = {p.name for p in (g.ROOT/self.root).glob('x*') if p.is_dir()}
        assert stored==set(self.runs), ('Unexpected or missing current scan folder',stored,self.runs)

        control = g.read(self.reference+'/data/reference.json')
        for i,(key,row) in enumerate(self.currents.items()):
            base = self.point_path(key)+'/data/'
            ref = g.read(base+'reference.json')
            inp = g.read(base+'summary.json')['reference']
            assert all(ref[k]==control[k] for k in ('SIESTA_lyh','wall_sha256','coil_sha256','groups')), key
            if key=='x0016':
                retry = ref['grid_extension_check']
                assert retry['rejected_executable_sha256']==control['SIESTA_exe_sha256']
                assert retry['identical_inputs'] and (retry['rejected_fac'],retry['fac'])==(.25,.22)
                assert ref['SIESTA_exe_sha256']=='d1e4f0639777fd3b4155dcf24ec66bee06afa507b1cf67a75828a2ca7c12077c'
                assert ref['patch_sha256']=='cbd1fbf9d3b14d17ff7009af47104dbab0d9c06939a82a886359a87d7ae21875'
            else:
                assert ref['SIESTA_exe_sha256']==control['SIESTA_exe_sha256'], key
            assert isclose(inp['Iphi_lcfs_A'],row['eq_A'],abs_tol=.001), key
            assert isclose(inp['p_axis_Pa'],1000*source['pressure0_kPa'],rel_tol=1e-7), key
            assert isclose(inp['beta_DESC_percent'],row['beta'],rel_tol=1e-8), key
            assert self.scan[i]['min_mid'] < 8/15 < 6/11 < self.scan[i]['max_mid'], key
            if key==REFERENCE:
                assert row['t']==1 and isclose(float(self.parameters[6][i]),ref['toroidal_flux_Wb'])
                assert all(isclose(float(r[i])*1000,a,abs_tol=1e-6)
                           for r,a in zip(self.coils[1:11],ref['currents_A']))
                continue
            assert ref['case']==key and ref['selected'] in ('LA','LB'), key
            assert g.read(base+'final_tracing.json')['grid']['mpol']==14, key
            for field,name in [('t','t'),('I_Redl_A','I_A'),('I_eq_A','eq_A'),('parallel_A','par_A')]:
                assert isclose(ref[field],row[name],rel_tol=1e-9), (key,field)
            for a,b,c,d in zip(ref['currents_A'],ref['extcur'],control['currents_A'],control['extcur']):
                assert isclose(a,b*c/d,abs_tol=1e-6), key

    def point_path(self, key):
        return self.reference if key==REFERENCE else self.root+'/'+key

    def label(self,key):
        return f'<span style="color:{self.colors[key]}">{self.points[key]}</span>'


def render_current_islands(g):
    scan = CurrentScan(g)

    def index():
        points, balance, orbits, lengths, images = [], [], [], [], []
        middle, mid47 = [], []
        avoid = ('2/5', '4/9', '1/2', '4/7')
        pending = []
        paired = {r:0 for r in FULL_SCAN}
        for key,row in scan.currents.items():
            base, label = scan.point_path(key), scan.label(key)
            links = ''.join(g.link(base+('/'+slug if slug else ''),title) for slug,title in PAGES)
            points.append([label+(' · 参考' if key==REFERENCE else '')+f'<br><span id="{key}">{key}</span>',
                           f'{row["t"]:g}',
                           f'<nav class="case-pages" aria-label="{key}">'+links+'</nav>'])
            force = g.read(base+'/data/force.json')
            stats = g.read(base+'/data/summary.json')
            final = force['ideal']
            if not final['converged']:
                pending.append(key)
            changes = stats['initial_to_final']
            balance.append([g.link(base+'/balance',label,'#history'),
                            sci(force['initial']['fsq'],2),sci(final['fsq'],2),
                            f'{final["FSQ_fraction"]["edge_.9_to_1"]:.1%}',
                            pct(changes['pressure']['shell_diff_L2rel']),
                            pct(changes['Jphi']['shell_diff_L2rel']),
                            f'{stats["final"]["Iphi_lcfs_A_lininterp"]/1000:.3f}'.replace('-','−')])
            if key==REFERENCE:
                continue
            checks = g.read(base+'/data/orbit_checks.json')
            desc = scan.scan[list(scan.points).index(key)]
            assert .5 < desc['min_mid'] < desc['max_mid'] < 4/7
            # A return point is located on the DESC grid. Its full orbit can leave the band.
            cells = []
            for ratio in avoid:
                roots = common_roots(checks[ratio]) if ratio in checks else []
                inside = [r for r in roots if all(.2 <= z['rho'] <= .9
                          for z in (r, r['native'], r['alternate']))]
                kinds = sorted({r['kind'] for r in inside})
                if ratio=='4/7' and inside:
                    mid47.append(scan.points[key])
                cells.append('、'.join(kinds) or '—')
            middle.append([g.link(base+'/topology',label,'#orbit-checks'),
                           f'{desc["min_mid"]:.5f}–{desc["max_mid"]:.5f}', *cells])
            types = []
            for ratio in FULL_SCAN:
                if ratio not in checks:
                    types.append('未检出')
                    continue
                matched = {x['kind'] for x in common_roots(checks[ratio])}
                if matched=={'O','X'}:
                    paired[ratio] += 1
                types.append('、'.join(sorted(matched)) or '未匹配')
            orbits.append([g.link(base+'/topology',label,'#orbit-checks'),*types])
            long = g.read(base+'/data/step_check_8192.json')
            traced = long['all']
            lengths.append([g.link(base+'/checks',label,'#poincare'),
                            g.read(base+'/data/final_tracing.json')['traces']['all']['survive'],
                            traced['complete512'],traced['complete1024'],len(traced['classification_change'])])
            cut = 'section_'+str(long['angles_deg'].index(90))
            caption = g.link(base+'/topology',label+' kA · '+key,'#cuts')
            images.append((cut,caption,f'{key} 终态庞加莱截面，φ = 90°',base+'/figures'))

        limits = ''
        if pending:
            which = ('七个工作点均' if len(pending)==len(scan.points) else
                     '、'.join(scan.points[k] for k in pending)+' kA 的工作点')
            limits = g.note(which+'未达到力平衡容差。以下截面与周期点只描述迭代结束时的磁场。')
        return (
            g.para('在分析二的等压温密扫描中，哪些共振在 SIESTA 终态仍能找到周期点？'
                   '六个工作点分别进行自由边界计算。温度倍率 t = 1 的对照沿用'
                   +g.link(scan.reference,'Case1 的 1.4% 参考结果')+'。')
            +g.io_index(('输入',[('points','温度倍率与电流')]),
                        ('计算',[('comparison','力残差与剖面变化')]),
                        ('磁场拓扑',[('middle','中间区域的有理面与周期点'),('islands','周期点复核'),('cuts','终态庞加莱截面')]),
                        ('数值核验',[('tracking','追踪长度与步长')]))
            +g.h('points','按净环向电流幅值选择工作点')
            +g.para('与'+g.link(scan.desc,'分析二的电流分解','#currents')+'采用相同顺序和配色。'
                    '表中电流取 DESC 的 |I<sub>Redl</sub>(1)|。温度乘以 t，密度除以 t，保持输入总压强剖面不变。'
                    'SIESTA 采用各点的平衡体电流和'+g.link(scan.desc,'十组线圈电流','#series-coils')+
                    '，共用同一真空室。自举电流、线圈电流和边界形状随工作点共同变化。')
            +'<div class="case-points">'+g.grid([CURRENT,'t','计算与后处理'],points,'等压温密扫描的 SIESTA 计算')+'</div>'
            +g.para('除 '+g.link(scan.point_path('x0016')+'/checks','53.673 kA','#build')+
                    ' 外，外扩网格的径向斜率系数均为 0.25。该点在靠壁处发生网格折叠，改用 0.22 后通过雅可比检查。'
                    '真空室位置不变，跨点比较时需考虑外侧网格分布的差异。')
            +g.h('comparison','力残差与剖面变化')
            +limits
            +g.para('边缘占比取参考网格 0.9 ≤ ρ ≤ 1 对终态 F² 的贡献。压强和 Jφ 的变化取参考 LCFS 内壳平均剖面'
                    '从 INIT 到 FINAL 的相对 L² 差。末列为终态参考 LCFS 包围的环向体电流。')
            +g.grid([CURRENT,'初始 F²','终态 F²','边缘占比','压强变化','Jφ 变化','终态 Iφ<br>kA'],
                    balance,'各扫描点的力残差与剖面变化',True)
            +g.h('middle','中间区域 · 0.2 ≤ ρ ≤ 0.9')
            +g.para('原扫描要求 DESC 的 |ι| 在这一范围内避开 4/10、4/9、4/8 和 4/7。'
                    '下表对照各点的 DESC 剖面范围与 SIESTA 终态的周期截点。'
                    '只有初筛及两种插值复核的截点都落在这个区间，才计入对应类型。')
            +g.grid([CURRENT,'DESC |ι| 范围','2/5','4/9','1/2','4/7'],middle,
                    '中间区域的 DESC 旋转变换与 SIESTA 周期截点',True)
            +g.para(('在 '+ '、'.join(mid47)+' kA 的终态中，检出了通过复核的 4/7 截点。' if mid47 else
                     '六个终态在此区间均未检出通过复核的 4/7 截点。')
                    +'表中 O、X 分别表示椭圆型和普通双曲型，横线表示没有满足上述条件的截点。'
                    'ρ 取自参考网格，截点落在区间内不能说明整条轨道都在区间内。'
                    '两个磁场的差异还受初始化、离散和剩余力残差影响。')
            +g.h('islands','终态周期点的步长与插值复核')
            +g.para('在 0.2 ≤ ρ ≤ 0.9 内，'+g.link(scan.desc,'七个 DESC 平衡的 |ι|','#series-rational')+
                    ' 都经过 8/15 和 6/11。下表的六个 SIESTA 终态中，在 8/15、6/11 和 1/2 处同时复现 '
                    f'O 型和 X 型点的分别有 {paired["8/15"]} 个、{paired["6/11"]} 个和 {paired["1/2"]} 个。')
            +g.para('8/15 的最低阶全环谐波为 (m, n) = (15, 8)，超过本次平衡的极向谱上限 M = 14。'
                    '检出对应的周期轨道不能证明原生磁场谱已解析 m = 15 分量。')
            +g.para('下表覆盖完整搜索范围。初筛在 φ = 0°、90° 的对称射线上，从 ρ = 0.012 扫描至 ρ &lt; 1.20，'
                    '包含参考 LCFS 外侧。各列为 |ι|。步长减半后，两种径向插值都找到同型根，'
                    '才计入表中。未检出表示初筛没有候选点，未匹配表示没有候选点同时通过两种复核。')
            +g.grid([CURRENT,*FULL_SCAN],orbits,'终态周期点的同型匹配',True)
            +g.para(g.link(scan.reference+'/topology','参考点的周期轨道','#islands')+
                    '只筛查 4/9、1/2 和 4/7，未按本表的两种插值复核，故保留在参考页。'
                    '未检出或未匹配均不能排除磁岛。同一 |ι| 可能对应不同径向位置。表中同时出现 O 和 X，'
                    '只说明两类点都通过了复核，不能据此将它们配成同一条岛链或推算岛宽。')
            +g.h('cuts','终态庞加莱截面 · φ = 90°')
            +g.para('六图均取 309 个起点，每场周期 512 步，最长追踪 8192 个场周期。'
                    '点击电流可查看同一磁场的五个截面。'
                    +g.link(scan.reference+'/topology','参考点的截面','#cuts')+'最长追踪 512 个场周期。')
            +g.gallery(*images)
            +g.h('tracking','追踪长度与步长')
            +g.para('中间三列给出追满相应场周期数的磁力线条数。末列固定 8192 个场周期的上限，'
                    '逐条比较加密前后的终止分类。点击电流可查看同序落点偏差。')
            +g.grid([CURRENT,'512 周期<br>512 步','8192 周期<br>512 步','8192 周期<br>1024 步','分类改变'],
                    lengths,'各工作点的追踪长度和每场周期步数对照',True)
            +g.para('步数按每场周期计。有限程绕转沿用 512 个场周期的基准结果。'
                    '追满上限不能证明磁面闭合，出界只表明磁力线离开有效插值区。'))

    first = scan.runs[0]
    g.render(scan.root,g.TITLES[scan.root],index,
             f'<a href="{first}/index.html">{scan.points[first]} kA 计算结果 →</a>')
    vessels = {render_case(g,scan,scan.point_path(key),'1.4%') for key in scan.runs}
    assert len(vessels)==1, 'Different vessel coefficients in the fixed-pressure scan'
