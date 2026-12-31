"""Case2, nominal 1.4%. Keep the 110-surface and the outer checks separate."""
import math
from types import SimpleNamespace
import ballooning as bal
import series


def method_data(g, path):
    data = g.read(path+'/result.json')
    checks = data['checks'] = g.read(path+'/checks.json')
    curve = data['spectrum'] = g.read(path+'/ballooning.json')
    ref = g.case2_spectra[-1]
    fixed = path == g.O21
    assert curve['case'] == ('M1' if fixed else 'M2')
    assert checks['source']=='8af249adc0dd6173402b75a1aa9a71f40fa9bc5a8937c90a494817a14f7879ff'
    assert checks['sha256']==checks['shear_summary']['sha256']
    assert checks['sha256']==('04ced688d226fa07e028b6a151f5c3572a6c6debc260f3d2ca9c9edbf1954910' if fixed else
                              '9bfd778b6323163d55a6ff534c15cd3bfab69102d17bde82b07ed9b1937ae489')
    assert checks['Phi_order'] == 12
    assert math.isclose(float(data['b'][11]), checks['Gsheet_A'], abs_tol=1e-8)
    assert all(max(checks['boundary_max_pct'][s]) < 1 for s in ('128', '192'))
    assert max(float(data['a'][7]), 1000*checks['force43']) < 1
    assert all(abs(float(data[k])-.01) < 1e-10 for k in ('eta_n','eta_T'))
    assert all(abs(t-s) < 1e-10 for t,s in zip(checks['profile_ratios'],(.01,.01,.0001)))
    if fixed:
        for j in (17,18):
            assert math.isclose(float(data['b'][j]),float(g.case2_reference[1][j][-1]),rel_tol=1e-8)
    s = data['scan']
    assert s['nominal_beta_pct'] == 1.4 and s['redl_81_and_161_max_pct'] <= .45
    assert .5 < s['min_mid'] <= s['max_mid'] < 4/7 and float(data['b'][12]) < 1
    g.check_column(data['a'],data['b'],s,check_resonances=True)
    bal.check_spectrum(curve,s)
    bal.check_outer(curve)
    bal.compare_surfaces(ref,curve,checks)
    return data


def sample_row(label,summary):
    return [label,f"{summary['unstable']} / {summary['visible']}",
            bal.scaled(summary['peak_lambda']),bal.fmt(summary['rho_peak_lambda'])]


def comparison(g):
    curves = [g.case2_spectra[-1],g.results[g.O21]['spectrum'],g.results[g.O22]['spectrum']]
    rows = []
    for key,c in zip(['参考平衡','方法一','方法二'],curves):
        rows.append(sample_row(key,c['summary'])+sample_row(key,c['outer']['summary'])[1:])
    for a,b in zip(g.results[g.O21]['checks']['sections_mm'],g.results[g.O22]['checks']['sections_mm']):
        assert all(a[k][0]==b[k][0] for k in ('axis_R','min_R','max_R'))
    assert curves[0]['summary']['unstable']>0
    assert all(d['summary']['unstable']==d['outer']['summary']['unstable']==0 for d in curves[1:])
    first,second=[g.results[k] for k in (g.O21,g.O22)]
    base,q1=first['checks']['QA_edge']
    assert base==second['checks']['QA_edge'][0]
    q2=second['checks']['QA_edge'][1]
    return (g.para('两种方法都从 Case2 的 1.4% 参考平衡出发，同时优化 LCFS、线圈与等离子体电流、磁通和面电流势。方法一固定温密剖面，方法二还可独立改变温度和密度。')
        + g.note('两种方法在两组网格的有效磁面上都未检出局部理想气球模失稳。方法一表明，本例保留原温密剖面也可以实现这一结果。电流与磁通同时发生变化，不能将致稳单独归因于边界形变。')
        + g.grid(['平衡','110 面 · 失稳 / 有效','峰值 (10⁻⁶)','峰值 ρ','外侧 · 失稳 / 有效','峰值 (10⁻⁶)','峰值 ρ'],rows,'局部理想气球模的两组径向采样',True)
        + g.para('只统计 Mercier 判据为正的磁面。外侧 41 面覆盖 0.75 ≤ ρ ≤ 1，其中 11 面与统一网格重合。两栏独立计数，采样面数不代表失稳区宽度。')
        + g.para(f'LCFS 上的 QA 误差 f<sub>B</sub> 从参考值 {base:.5f} 变为方法一的 {q1:.5f} 和方法二的 {q2:.5f}。'
                 f'相对参考值的变化分别为 {(q1/base-1)*100:+.1f}% 和 {(q2/base-1)*100:+.1f}%。'))


def section_change(g,checks):
    items=checks['sections_mm']
    assert [p['phi'] for p in items]==[0,math.pi/2]
    rows=[]
    for pos,s in zip(('0','π/2'),items):
        assert all(0<inner<axis<outer for inner,axis,outer in zip(s['min_R'],s['axis_R'],s['max_R']))
        rows.append([pos, *(f"{s[k][1]-s[k][0]:+.3f}" for k in ('axis_R','min_R','max_R'))])
    return (g.grid(['φ','磁轴 ΔR (mm)','LCFS 内侧 ΔR (mm)','LCFS 外侧 ΔR (mm)'],rows,
                   '优化终态相对参考平衡的径向位置变化',True)
            +g.para('以终态减参考值，正值表示 R 增大。内侧、外侧分别取该截面 LCFS 上 361 个采样点的最小、最大 R。两处的位移只描述对应截面。'))


def sampling(g,fixed):
    common = ('参考峰值在 ρ = 0.825。初段取 ζ₀ = 0，α = 0 时优化 ρ = 0.75、0.7875、0.825、0.85625、0.89，'
              'α = π 时优化 ρ = 0.8875、0.90、0.90625、0.9125、0.91875。沿场区间为 ±12π，取 4 800 点。')
    if fixed:
        detail = ('为降低局部边界残差，对峰值邻域增加角向权重。末段采用相同的十个磁面，沿场取 3 000 点。三项残差沿用 DESC 的默认归一化，'
                  '验收时对完整 LCFS 直接计算局部归一化残差。')
    else:
        detail = ('在外侧相邻采样面间发现窄峰后，末段在 α = 0 的八个磁面和 α = π 的四个磁面优化，覆盖 ρ = 0.86125 附近。取 ζ₀ = 0，沿场在 ±20π 内取 4 000 点。'
                  '复核时独立改变采样位置和沿场分辨率。')
    return g.para(common+detail)


def refinements(g,data,label):
    detail=data['checks']['line_refinement']
    out=data['spectrum']['outer']
    ref=g.case2_spectra[-1]['outer']
    rows=[sample_row(k,q['summary']) for k,q in [('参考平衡',ref),(label,out)]]
    common=[new for old,new,d0,d1 in zip(ref['lambda_max'],out['lambda_max'],ref['D_Mercier'],out['D_Mercier'])
            if old>0 and d0>0 and d1>0]
    total=ref['summary']['unstable']
    assert common and max(common)<0
    lines=[[bal.fmt(r),*(bal.scaled(x) for x in vals)] for r,*vals in
           zip(detail['rho_check'],detail['initial'],detail['refined'],detail['longer'])]
    return (g.h('window','外侧磁面与局部窗口')
        + g.para('在 ρ = 0.75 至 1.00 之间以 0.00625 为间隔，独立计算 41 面。各面与统一网格使用相同的 32 个场线标签和 33 个偏移角。')
        + g.grid(['平衡','失稳 / 有效','最大 λ (10⁻⁶)','峰值 ρ'],rows,'外侧磁面的全角度复核',True)
        + g.para(f"参考平衡的 {total} 个外侧失稳面中，优化后有 {len(common)} 个仍满足 Mercier 筛选。"
                 f"这些磁面的本征值均转为负，最大值为 {bal.scaled(max(common))} × 10⁻⁶。")
        + g.gallery(('outer','外侧局部理想气球模'),kind='one')
        + bal.focus_table(g,[g.case2_spectra[-1],data['spectrum']],['参考平衡',label])
        + g.h('along','沿场加密与离散误差')
        + g.para('先保持场线长度并将步长减半，再保持原步长并将场线长度加倍。表内本征值均以 10⁻⁶ 为单位。')
        + g.grid(['ρ','±40π · 16 001 点','±40π · 32 001 点','±80π · 32 001 点'],lines,label+'沿场加密复核',True)
        + g.para('局部理想气球模的结论受径向和角度采样限制，不能据此判断全局理想模稳定性或非线性饱和。')
        + low_shear(g,data['checks']['shear_summary'])
        + bal.data_link(g)
        + g.para('<a href="result.json">平衡参数与剖面统计</a>　<a href="checks.json">独立核验数据</a>'))


def low_shear(g,q):
    assert q['alpha']==0 and q['step']==.0005 and q['main_step']==.0025
    assert q['zeta0'][1]==0 and len(q['zeta0'])==3
    assert [r['line'] for r in q['tests']]==['40x16001','40x32001','80x32001']
    loc=q['tests'][0]['low_shear']
    window=f"{loc['rho0']:.4f} 至 {loc['rho1']:.4f}"
    data=[]
    for line in q['tests']:
        main,near=line['main'],line['low_shear']
        assert main['n']==21 and near['n']==41
        assert main['peak_three']>=main['peak'] and near['peak_three']>=near['peak']
        data.append([f"±{line['half_pi']:.0f}π · {line['points']:,}".replace(',', ' '),
                     bal.scaled(main['peak_three']),bal.scaled(near['peak_three']),
                     bal.fmt(near['rho_peak_three']),str(near['positive_three'])])
    return (g.sub('剪切过零附近的窄峰检查')
        + g.para(f"最外侧剪切零点在 ρ = {max(q['roots']):.6f}。在 ρ = {window} 每隔 0.0005 取一点，另在主失稳区 ρ = 0.80 至 0.85 每隔 0.0025 取一点。"
                 '各面固定 α = 0，取 ζ₀ = 0、±π/32。下表报告三组角度的原始本征值最大值，独立于 Mercier 筛选后的全角度统计。')
        + g.grid(['沿场区间与点数','主区峰值','零剪切窗口峰值','窗口峰值 ρ','窗口正值面数'],data,
                 '两组局部扫描的原始本征值，单位 10⁻⁶',True)
        + g.para('延长场线会改变负本征值的大小。三个设置下的符号一致，负值的绝对大小仍对场线长度敏感。'))


def island_input(g,path):
    data=g.results[path]
    label='方法一' if path==g.O21 else '方法二'
    ref=g.case2_reference
    def pair(rows,values):
        return [[r[-1],v] for r,v in zip(rows,values)]
    tables=g.desc_tables(pair(ref[0],data['a']),pair(ref[1],data['b']),[ref[2][-1],data['scan']])
    def show(name):
        return g.matrix(*tables[name],columns=['指标','参考平衡',label])
    return (g.para('磁岛分析采用'+g.link(path,label+'的 1.4% DESC 终态')+'和对应的线圈电流。')
        + g.io_index(('输入',[('state','终态与磁通'),('coils','线圈与面电流')]),
                     ('剖面与几何',[('rational','旋转变换和有理面'),('shape','磁面形状')]),
                     ('磁场拓扑',[('islands','磁岛判定')]))
        + g.h('state','平衡输入与磁通')
        + show('parameters')
        + g.para('线圈几何沿用 CFQS 原设计，总环向磁通和等离子体电流取自同一优化终态。')
        + g.h('coils','线圈与面电流')
        + show('coils')
        + g.h('rational','旋转变换与有理面')
        + show('iota')
        + g.figure('iota','旋转变换剖面','参考平衡与'+label+'终态',path)
        + g.para('表中列出 |ι| 与指定有理数的交点。交点只提供候选位置，不能单独确定磁岛的存在或宽度。')
        + g.h('shape','磁面与磁轴')
        + g.figure('section','两个环向位置的磁面截面','参考平衡与'+label+'终态',path)
        + g.h('islands','磁岛判定')
        + g.note('本页列出 DESC 输入。优化终态的 SIESTA-lyh 庞加莱截面、周期轨道与收敛核验待补充。')
        + g.para('可单独查看'+g.link(g.I2+'/b14','优化前的 1.4% 参考平衡磁岛分析')+'。'))


def context(g):
    values=dict(vars(g))
    values.update(D=g.D2,TRANSITION=g.TRANSITION2,BOOTSTRAP=g.BOOTSTRAP2,
                  O1=g.O21,O2=g.O22,a=g.case2_reference[0],b=g.case2_reference[1],
                  scan=g.case2_reference[2],ref_spectra=g.case2_spectra)
    return SimpleNamespace(**values)


def transition_window(g):
    samples=g.read(g.here+'/local.json')
    assert len(samples)==9
    lines=[]
    for xi in (.8,.9,1.):
        group=sorted([s for s in samples if s['xi']==xi],key=lambda s:(s['zeta_halfwidth_pi'],s['num_zeta']))
        assert [(s['zeta_halfwidth_pi'],s['num_zeta']) for s in group]==[(40,16001),(40,32001),(80,32001)]
        for i,s in enumerate(group):
            assert len(s['rho'])==len(s['D_Mercier'])==len(s['lambda3'])
            valid=[(max(lam),rho) for rho,d,lam in zip(s['rho'],s['D_Mercier'],s['lambda3']) if d>0]
            assert all(len(v)==3 for v in s['lambda3'])
            assert abs(max(valid)[0]-s['peak'])<5e-13
            assert sorted(r for y,r in valid if y>0)==sorted(s['positive_rho'])
            if xi==1:
                final=g.results[g.O22]['checks']['shear_summary']['tests'][i]
                for k in ('main','low_shear'):
                    assert s[k]['peak']==final[k]['peak_three'] and s[k]['at']==final[k]['rho_peak_three']
            lines.append([bal.fmt(xi),f"±{s['zeta_halfwidth_pi']:g}π · {s['num_zeta']:,}".replace(',',' '),
                          *[bal.scaled(s[k]['peak']) if s[k]['vis'] else '—' for k in ('main','low_shear')],
                          bal.fmt(s['rho_peak']),str(len(s['positive_rho']))])
    near=[s for s in samples if s['xi']==.9]
    base=next(s for s in near if s['num_zeta']==16001)
    positive=sorted(base['positive_rho'])
    brief=''
    if positive and all(s['peak']>0 for s in near):
        brief=g.note(f"ξ = 0.9 时，三种沿场设置均检出正本征值。基准设置中，正值采样点位于 ρ = {bal.fmt(positive[0])} 至 {bal.fmt(positive[-1])}，"
                     f"峰值为 {bal.scaled(base['peak'])} × 10⁻⁶，位于 ρ = {bal.fmt(base['rho_peak'])}。仅看 ρ = 0.825 的符号会漏掉这一窄峰。")
    return (g.sub('接近终态时的窄峰复核')
            +g.para('固定 α = 0，取 ζ₀ = 0、±π/32。主窗口 ρ = 0.80 至 0.85 的步长为 0.0025，外侧剪切零点两侧各 0.01 内的步长为 0.0005。'
                    '各窗口只统计 Mercier 判据为正的磁面。峰值位置和正值面数取两窗口并集，单独列示，不计入 140 面统计。')
            +g.grid(['ξ','沿场区间与点数','主窗口峰值','剪切零点附近峰值','峰值 ρ','正值面数'],lines,
                    '三个偏移角的局部最大本征值，单位 10⁻⁶',True)
            +brief
            +g.gallery(('local','外侧剪切零点附近的窄峰和径向采样位置'),kind='one')
            +g.para('<a href="local.json">局部窗口的磁剪切、Mercier 判据及三组角度的本征值</a>'))


def transition(g):
    q=context(g)
    data=g.read(g.here+'/path.json')
    records=data['records']
    reference=q.ref_spectra[-1]
    final=g.results[g.O22]['spectrum']
    bal.check_transition(data,reference,final)
    outer=g.read(g.here+'/outer.json')
    assert data['desc']=='0.17.4' and data['fixed_rho']==.825
    assert data['coordinates']['xi']==[p['xi'] for p in records]==[s['xi'] for s in outer]
    assert data['coordinates']['xi']==[0,.2,.4,.6,.8,.9,1] and data['max_shared_delta']<=5e-13
    for idx,endpoint in [(0,reference),(-1,final)]:
        for field in ('rho','lambda_max','D_Mercier'):
            assert outer[idx][field]==endpoint['outer'][field]
    rows=[]
    for item,v,values,mask in zip(records,outer,data['lambda_max'],data['mercier_positive']):
        t=item['xi']
        assert v['rho']==bal.OUTER and len(values)==len(mask)==110
        assert item['redl'] <= .45 and max(item[k] for k in ('Bn','Pt','Amp'))<1
        assert .5<item['lo']<=item['hi']<4/7
        for k in ('n','T'):
            assert math.isclose(item[k], (1-t)*records[0][k]+t*records[-1][k],rel_tol=1e-9)
        merged={}
        for rr,yy,ok,which in [(bal.GRID,values,mask,'fine'),(bal.OUTER,v['lambda_max'],[x>0 for x in v['D_Mercier']],'outer')]:
            best=max(y for y,keep in zip(yy,ok) if keep)
            assert abs(best-item[which]['peak']) < 5e-13
            assert [r for r,y,keep in zip(rr,yy,ok) if keep and y>0]==item[which]['pos']
            for r,y,keep in zip(rr,yy,ok):
                if r in merged:
                    assert abs(merged[r][0]-y)<5e-13 and merged[r][1]==keep
                merged[r]=(y,keep)
        valid=[(y,r) for r,(y,keep) in merged.items() if keep]
        assert len(merged)==140 and len(valid)==item['combined']['vis']
        assert sum(y>0 for y,r in valid)==item['combined']['n']
        assert abs(max(valid)[0]-item['combined']['peak'])<5e-13
        assert mask[bal.GRID.index(.825)] and values[bal.GRID.index(.825)]==item['fixed']
        rows.append([bal.fmt(t),bal.scaled(item['fine']['peak']),bal.scaled(item['outer']['peak']),
                     bal.fmt(item['combined']['at']),str(item['combined']['n'])+' / '+str(item['combined']['vis']),
                     bal.scaled(item['fixed'])])
    changes=[f"ξ = {bal.fmt(left['xi'])} 至 {bal.fmt(right['xi'])}"
             for left,right in zip(records,records[1:]) if (left['combined']['n']>0)!=(right['combined']['n']>0)]
    bracket=('两组网格合并后，相邻采样点之间出现符号变化的区间为'+'、'.join(changes)+'。区间端点只给出离散扫描结果。'
             if changes else '合并采样后，相邻工作点的最大本征值没有改变符号。')
    missed=[bal.fmt(t['xi']) for t in records if not t['fine']['n'] and t['outer']['n']]
    if missed:
        bracket+='在 ξ = '+'、'.join(missed)+' 处，统一网格未检出失稳，外侧加密后检出正值。'
    gradient_drop=100*(1-records[-1]['grad']/records[0]['grad'])
    assert all(u['grad']>v['grad'] for u,v in zip(records,records[1:]))
    assert records[-2]['shear']>records[-1]['shear']>records[0]['shear']
    outer_count=[len(p['outer']['pos']) for p in records]
    assert outer_count==[30,29,27,25,14,1,0]
    return (g.para('从 Case2 的'+g.link(g.D2,'1.4% 参考平衡','#stability')+'到'+g.link(g.O22,'方法二终态')+
                   '，温密剖面的变化如何影响气球模失稳区？每个中间点只给定温密剖面，其余变量通过自由边界平衡和自举电流自洽求解。')
        + series.series_index(q,inputs=[('path','端点与剖面插值')],
            calculation=[('solve','中间平衡'),('series-residual','平衡残差')],
            analysis=[('sign','气球模转变'),('resolution','外侧复核'),('response','梯度与磁剪切')])
        + g.h('path','输入 · 端点与温密剖面')
        + g.para('ξ = 0 沿用原参考平衡，ξ = 1 沿用方法二的优化终态。逐点核对两个端点的气球模本征值和 Mercier 筛选，均与各自来源一致。对每个物理量 X ∈ {n, T}，分别插值轴值和以磁轴归一化的形状。')
        + g.items('轴值 X₀(ξ) = (1 − ξ) X₀,ref + ξ X₀,opt。','归一化形状 F(ρ,ξ) = (1 − ξ) F<sub>ref</sub>(ρ) + ξ F<sub>opt</sub>(ρ)，其中 F = X / X₀。',
                  '实际剖面 X(ρ,ξ) = X₀(ξ) F(ρ,ξ)。电子和离子的温度与密度分别相同，以 eV 为温度单位时，总压强为 p = 2enT。')
        + g.gallery(('nt','温密剖面过渡'),('pressure','总压强剖面'))
        + g.h('solve','计算 · 固定给定温密剖面的自由边界平衡')
        + g.para('每个中间点固定 n、T 的轴值与全部径向系数，求解线圈电流、LCFS、等离子体电流剖面、总环向磁通及面电流势。维持 R₀、A 和边界 G，检查 QA–Redl 自洽、旋转变换与自由边界条件。局部气球模只在求解后计算。')
        + g.para('实际体平均比压由所得平衡确定。这条路径连接一组独立静态平衡，ξ 表示剖面过渡比例，与优化迭代次数和放电时间无关。')
        + series.render_series(q)
        + g.h('sign','局部理想气球模 · 失稳区随 ξ 的变化')
        + g.note(bracket)
        + g.gallery(('peak','峰值随 ξ 的变化'),('map','失稳磁面的径向分布'))
        + g.grid(['ξ','110 面峰值','外侧峰值','合并峰值 ρ','失稳 / 有效','ρ = 0.825'],rows,'本征值以 10⁻⁶ 为单位，计数来自合并后的 140 个磁面',True)
        + g.h('resolution','外侧复核 · 0.75 ≤ ρ ≤ 1')
        + g.para('统一网格在外侧的间距为 0.025。补充网格将间距减至 0.00625，两者有 11 面重合，去重后共 140 面。只在各自 D<sub>Mercier</sub> &gt; 0 的位置取最大值。')
        + g.para('在外侧等间距网格上，按 ξ 递增排列，失稳面数依次为 '+'、'.join(map(str,outer_count))+
                 '。前五个点的外侧峰值都在 ρ = 0.825，ξ = 0.9 时移至 ρ = 0.85625。')
        + g.gallery(('balloon','统一网格上的气球模剖面'),('detail','外侧磁面加密'),('outer','统一网格与合并网格的峰值'))
        + transition_window(g)
        + g.h('response','参考峰值磁面上的压强梯度与磁剪切')
        + g.para('参考平衡的峰值在 ρ = 0.825。固定这一归一化半径比较，避免各工作点的峰值位置移动影响判断。')
        + g.gallery(('gradient','总压强梯度'),('shear','磁剪切'))
        + g.grid(['ξ','−dp/dρ (kPa)','磁剪切','λ (10⁻⁶)','边缘 I (kA)'],
                 [[bal.fmt(t['xi']),f"{t['grad']:.3f}",f"{t['shear']:.5f}",bal.scaled(t['fixed']),f"{t['edge']:.3f}"] for t in records],
                 '固定 ρ = 0.825 比较梯度、磁剪切和本征值，电流取 LCFS 包围的总电流',True)
        + g.para(f"ρ = 0.825 处的压强梯度幅值逐点下降，终态较起点低 {gradient_drop:.1f}%。"
                 f"磁剪切从 {records[0]['shear']:.4f} 变到 ξ = 0.9 时的 {records[-2]['shear']:.4f}，终态回到 {records[-1]['shear']:.4f}。")
        + g.para('剖面变化伴随自举电流和磁几何响应，仅凭这条路径无法分别确定压强梯度和磁剪切的因果贡献。'+g.link(g.BOOTSTRAP2,'分析二')+'另行固定压强，比较不同电流下的响应。')
        + series.data_links(q,'path.json','过渡参数、共同磁面与统一网格本征值')
        + g.para('<a href="outer.json">外侧 41 面复核数据</a>'))


def bootstrap(g):
    q=context(g)
    data=g.read(g.here+'/bootstrap.json')
    rows=data['rows']
    meta=g.read(g.here+'/series/meta.json')
    scans=g.read(g.here+'/series/scan.json')
    assert len(rows)>=5 and [v['case'] for v in rows]==meta['keys']
    ref=rows[meta['keys'].index('x0000')]
    assert ref['t']==1 and data['rho_star']==.825
    original=g.case2_spectra[-1]
    for name in ('rho','lambda_max','D_Mercier'):
        assert ref['spectrum'][name]==original[name]
        # The bootstrap export keeps the uniform-grid value at all 11 repeated radii.
        merged=dict(zip(bal.OUTER,original['outer'][name]))
        merged.update(zip(bal.GRID,original[name]))
        assert ref['outer'][name]==[merged[x] for x in bal.OUTER]
    assert [r['case'] for r in data['pressure_check']]==meta['keys']
    dp=max(r['max_dp_Pa'] for r in data['pressure_check'])
    assert dp<1e-9
    i=bal.GRID.index(data['rho_star'])
    table,peaks,outer_rows=[],[],[]
    for r,s,c in zip(rows,scans,meta['labels']):
        assert abs(float(c)-r['I'])<=.00051
        assert abs(r['I_A']+1000*r['I'])<.01
        assert abs(r['I_A']-r['par_A']-r['press_A'])<.01
        assert math.isclose(r['n0']*r['t'],ref['n0'],rel_tol=1e-10)
        assert math.isclose(r['T0']/r['t'],ref['T0'],rel_tol=1e-10)
        assert math.isclose(3.204353268*r['T0']*r['n0'],data['pressure0_kPa'],rel_tol=1e-10)
        assert s['redl_81_and_161_max_pct']<=.45 and .5<s['min_mid']<=s['max_mid']<4/7
        assert .01<=s['nu_e05']<=1 and .01<=s['nu_i05']<=1
        assert r['spectrum']['rho']==bal.GRID and r['outer']['rho']==bal.OUTER
        paired={}
        for group in ('spectrum','outer'):
            sub=r[group]
            for rr,y,d in zip(sub['rho'],sub['lambda_max'],sub['D_Mercier']):
                if rr in paired:
                    old,ok=paired[rr]
                    assert abs(old-y)<=5e-13 and ok==(d>0)
                paired[rr]=y,d>0
        assert len(paired)==140 and r['common']['rho']==.825
        assert r['common']['D_Mercier']>0 and abs(r['common']['lambda_max']-r['spectrum']['lambda_max'][i])<=5e-13
        expected=r['merged_summary']
        valid=[(y,x) for x,(y,keep) in paired.items() if keep]
        assert expected['visible']==len(valid) and expected['unstable']==sum(y>0 for y,x in valid)
        assert expected['peak_lambda']>0 and abs(max(valid)[0]-expected['peak_lambda'])<5e-13
        assert expected['rho_peak_lambda']==max(valid)[1]
        outside=r['outer']
        positive=[x for x,y,d in zip(outside['rho'],outside['lambda_max'],outside['D_Mercier']) if d>0 and y>0]
        nvis=sum(d>0 for d in outside['D_Mercier'])
        outer_rows.append([f"{r['I']:.3f}",f"{len(positive)} / {nvis}",bal.spans(positive,bal.OUTER)])
        table.append([f"{r['t']:.4g}",f"{r['n0']:.4f}",f"{r['T0']:.4f}",
                      *(f'{r[k]/1000:+.4f}' for k in ('par_A','press_A','I_A','eq_A'))])
        peaks.append([f"{r['I']:.3f}",bal.scaled(s['peak_lambda']),bal.scaled(expected['peak_lambda']),
                      bal.fmt(expected['rho_peak_lambda']),f"{expected['unstable']} / {expected['visible']}",
                      f"{r['common']['shear']:+.5f}",bal.scaled(r['common']['lambda_max'])])
    assert all(u['I']<v['I'] for u,v in zip(rows,rows[1:]))
    low,high=rows[0],rows[-1]
    spread=high['I']-low['I']
    dpar=(high['par_A']-low['par_A'])/1000
    dpress=(high['press_A']-low['press_A'])/1000
    assert abs(dpar+dpress+spread)<3e-5
    vals=[r['merged_summary']['peak_lambda'] for r in rows]
    reduction=100*(1-vals[-1]/ref['merged_summary']['peak_lambda'])
    refidx=rows.index(ref)
    shared=[i for i in range(len(bal.GRID)) if all(row['spectrum']['D_Mercier'][i]>0 for row in rows)]
    counts=[sum(r['spectrum']['lambda_max'][i]>0 for i in shared) for r in rows]
    assert len(shared)==data['common_visible'] and counts==data['common_unstable']
    trend=('随电流幅值增大而逐点降低' if all(u>v for u,v in zip(vals,vals[1:])) else
           '随电流幅值增大而逐点升高' if all(u<v for u,v in zip(vals,vals[1:])) else
           '在采样区间内呈非单调变化')
    return (g.para('固定'+g.link(g.D2,'Case2 的 1.4% 参考平衡')+'的总压强剖面，比较自举电流大小不同、仍有局部气球模失稳的工作点。'
                   '本组沿用参考温密形状，'+g.link(g.TRANSITION2,'分析一')+'则改变剖面形状并跟踪稳定性转变。')
        + series.series_index(q,inputs=[('ratio','等压温密比例')],
            calculation=[('solve','自洽平衡与选点'),('series-residual','平衡残差')],
            analysis=[('currents','电流分解'),('response','电流与磁剪切'),('sign','气球模响应')])
        + g.h('ratio','输入 · 固定压强，改变温密比例')
        + g.para('以 t 表示相对参考温度的倍率。每个 ρ 上取 T = t T<sub>ref</sub>、n = n<sub>ref</sub> / t，'
                 '电子和离子具有相同的温度与密度。总压强 p = 2enT 及其对 ρ 的导数保持不变。')
        + g.para(f"轴上压强为 {data['pressure0_kPa']:.4f} kPa。t = 1 沿用参考平衡。为扩大扫描范围，不要求温密同时高于 1.2% 参考点。")
        + g.para(f"若要求芯部温密相对 1.2% 点都不下降，t 只能取 {data['old_t_min']:.4f} 至 {data['old_t_max']:.4f}。"
                 f"本次主扫描取 {low['t']:g} 至 {high['t']:g}，各采样点总压强与参考值的最大绝对差为 {dp:.3g} Pa。")
        + g.gallery(('operating-window','温密比例与运行条件'),kind='one')
        + g.h('solve','计算 · 自由边界与 QA–Redl 自洽')
        + g.para('每组固定温密剖面和线圈位置，调整线圈电流、LCFS、等离子体电流、总环向磁通和 12 阶面电流势。按参考平衡标准核验体力、边界三项、装置参数、QA–Redl 自洽、碰撞率、密度上限和有理面。')
        + g.para('气球模只在求解后计算。各点按 LCFS 上 |I<sub>Redl</sub>| 从小到大排列，表中的电流分量保留符号。')
        + series.render_series(q)
        + g.h('currents','平行驱动与压强梯度对环向电流的贡献')
        + g.para('自洽性比较磁面平均 ⟨J·B⟩ 与 QA–Redl 驱动。DESC 的 <code>current Redl</code> 是与该驱动相容的包围净环向电流，包含平行项和压强梯度项。')
        + g.grid(['t','n₀ (10¹⁹ m⁻³)','T₀ (keV)','I∥ (kA)','I<sub>p′</sub> (kA)','I<sub>Redl</sub> (kA)','I<sub>eq</sub> (kA)'],table,'LCFS 包围的环向电流及分量',True)
        + g.para(f"以电流幅值最高的一档减最低的一档，平行项变化 {dpar:+.3f} kA，压强梯度项变化 {dpress:+.3f} kA。"
                 "压强剖面固定时，压强梯度项仍随平衡磁场和几何变化。")
        + g.gallery(('current-response','净环向电流对温密比例的响应'),('parallel-drive','平行自举驱动'))
        + screening(g,data)
        + g.h('response','固定归一化磁面上的磁剪切和局部本征值')
        + g.para(f"取参考平衡峰值所在的 ρ = 0.825。各点在这里的 −dp/dρ 均为 {data['grad_kPa']:.4f} kPa。同步比较磁剪切与气球模本征值，避免峰值位置移动造成混淆。")
        + g.gallery(('shear-response','磁剪切响应'),('susceptibility','本征值与自举电流'))
        + g.h('sign','气球模在失稳区内的变化')
        + g.note(f"本组 {len(rows)} 个平衡的 |I<sub>Redl</sub>| 从 {low['I']:.3f} 到 {high['I']:.3f} kA，跨度 {spread:.3f} kA。合并网格的最大本征值{trend}。")
        + g.grid(['|I<sub>Redl</sub>| (kA)','110 面峰值','合并峰值','峰值 ρ','失稳 / 有效','ŝ(0.825)','λ(0.825)'],peaks,'本征值以 10⁻⁶ 为单位，失稳面数与有效面数取合并网格',True)
        + g.para(f"统一 110 面网格上，各档共同满足 Mercier 条件的磁面有 {len(shared)} 个。仅在这些磁面比较，按电流幅值递增排列，失稳面数依次为 "+'、'.join(map(str,counts))+'。')
        + g.gallery(('spectrum-map','气球模的径向分布'),('outer','外侧磁面与合并网格复核'))
        + g.grid(['|I<sub>Redl</sub>| (kA)','失稳 / 有效','正值采样范围 ρ'],outer_rows,
                 '外侧等间距网格，ρ = 0.75 至 1，间距 0.00625',True)
        + g.para(f"最高电流档的峰值较参考平衡降低 {reduction:.1f}%，外侧失稳面计数由 {outer_rows[refidx][1]} 变为 {outer_rows[-1][1]}。"
                 '峰值降低并不意味着失稳区域同步缩小。表中列出连续正值采样点首尾位置，实际过零位置仍受网格间距限制。')
        + peak_check(g,rows)
        + g.para('外侧网格在 0.75 ≤ ρ ≤ 1 取 41 面，11 个重合位置沿用统一网格数据，去重后共 140 面。所有工作点均保留局部失稳。'
                 '温密比例同时改变碰撞率、自洽电流和磁几何。这里比较的是联合响应，不能单独据此推断自举电流的因果作用或非线性饱和。')
        + series.data_links(q,'bootstrap.json','自举电流、磁剪切与本征值数据'))


def peak_check(g,rows):
    tests=[]
    for row in rows:
        v=row['peak_check']
        assert v['rho']==row['merged_summary']['rho_peak_lambda'] and v['alpha']==v['zeta0']==0
        assert abs(v['gpu']-row['merged_summary']['peak_lambda'])<5e-13
        assert math.isclose(abs(v['gpu']-v['cpu_40_16001']),v['abs_gpu_cpu'],abs_tol=1e-14)
        tests.append([f"{row['I']:.3f}",bal.fmt(v['rho']),*(bal.scaled(v[k]) for k in
                      ('gpu','cpu_40_16001','cpu_40_32001','cpu_80_32001'))])
    variations=[v['peak_check'] for v in rows]
    step=max(abs(x['step_change_pct']) for x in variations)
    length=max(abs(x['length_change_pct']) for x in variations)
    return (g.sub('峰值磁面的沿场复核')
            +g.para('对每个工作点固定原峰值磁面及 α = ζ₀ = 0，先在相同网格下核对 GPU 与 CPU 结果，再分别减半步长和加倍场线长度。复核不重新搜索其他磁面和角度。')
            +g.grid(['|I<sub>Redl</sub>| (kA)','ρ','GPU · 基准','CPU · 基准','CPU · 步长减半','CPU · 长度加倍'],tests,
                    '本征值以 10⁻⁶ 为单位。基准为 ±40π、16 001 点，后两列各取 32 001 点',True)
            +g.para(f'相对 CPU 基准，步长减半时各点的最大相对变化为 {step:.4f}%，长度加倍时为 {length:.2g}%。'))


def screening(g,data):
    tests=data['screening']
    assert {t['case'] for t in tests if t['main']}=={r['case'] for r in data['rows']}
    other=[test for test in tests if not test['main']]
    if not other:
        return ''
    pairs=[]
    for t in other:
        near=min(data['rows'],key=lambda r:abs(r['I_A']-t['I_A']))
        gap=abs(near['I_A']-t['I_A'])
        pairs.append([f"{t['t']:.4g}",f"{t['I_A']/1000:.5f}",f"{near['t']:.4g}",
                      f"{near['I_A']/1000:.5f}",f"{gap:.2f}"])
    return (g.sub('电流档位的选择')
            +g.para('七个平衡通过验收，选取五档进行完整后处理。电流间距约为 '+ '、'.join(f'{x:.3f}' for x in data['spacing_kA'])+' kA。'
                    '其余两点集中在高电流端，均只做平衡核验。下表按电流幅值匹配最近的入选点。')
            +g.para('t = 1.10 和 1.25 对应的电流差小于 1 A。两个平衡各自的边缘净环向电流与 Redl 值相差约 22 A，因此将它们视为同一电流档。')
            +g.grid(['候选 t','候选 I (kA)','入选 t','入选 I (kA)','绝对差 (A)'],pairs,'已通过平衡核验的补充候选和最近的主序列电流',True))
