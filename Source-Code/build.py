"""Build the CFQS reference site from the checked display tables and figures. Python 3.9+."""
import sys
sys.dont_write_bytecode=True
from siesta import ReferenceScan, render_siesta
from current_islands import render_current_islands
from transition import render_transition
from bootstrap_scan import render_bootstrap
import ballooning as bal
import case2_study as study
from pathlib import Path
from html import escape as esc, unescape
from urllib.parse import quote
import json, re, struct

site_api=sys.modules[__name__]
ROOT=Path(__file__).resolve().parents[1]
BASE='https://yihui-l.github.io/TASK1-CFQSstability/'
REPO='https://github.com/Yihui-L/TASK1-CFQSstability'
PREP='数据准备'
S,P,B,V=['数据准备/'+s for s in ['剖面形状控制公式','DESC数值精度','自由边界指标校准','CFQS真空场优化']]
D='Case1/参考平衡DESC'
D2='Case2/参考平衡DESC'
D4='Case4/参考平衡DESC'
I='Case1/参考平衡SIESTA'
I2='Case2/参考平衡SIESTA'
I4='Case4/参考平衡SIESTA'
O1='Case1/优化方法一：单纯形变'
O2='Case1/优化方法二：剖面调整'
METHODS={
    O1:'固定密度和温度剖面，考察磁面形变与自洽电流调整对局部气球模的影响。',
    O2:'在方法一的基础上放开密度和温度剖面，两者的边缘值均保持为各自轴值的 1%。',
}
ISLANDS={O1:'Case1/优化结果一：磁岛分析',O2:'Case1/优化结果二：磁岛分析'}
TRANSITION='Case1/分析一：优化路径过渡'
BOOTSTRAP='Case1/分析二：自举电流分析'
CURRENT_ISLANDS='Case1/分析二：磁岛分析'
ANALYSES={
    TRANSITION:'从参考平衡过渡到方法二终态，追踪气球模由不稳定转为稳定的区间。',
    BOOTSTRAP:'固定参考平衡的压强剖面，改变温度与密度之比，在仍有局部失稳的平衡间比较自举电流与气球模。',
    CURRENT_ISLANDS:'沿用分析二的自举电流扫描，比较六个平衡与 1.4% 参考点的 SIESTA 力残差、剖面变化和终态磁场拓扑。',
}
OPTIMIZATIONS={
    O1:METHODS[O1],ISLANDS[O1]:'以单纯形变后的 DESC 平衡为输入，检查终态庞加莱截面、有理面和周期轨道。',
    O2:METHODS[O2],ISLANDS[O2]:'以剖面调整后的 DESC 平衡为输入，检查终态磁场、力平衡和周期轨道的数值敏感性。',
}
def in_case2(path):
    assert path.startswith('Case1/')
    return 'Case2/'+path.split('/',1)[1]
O21,O22,TRANSITION2,BOOTSTRAP2=map(in_case2,(O1,O2,TRANSITION,BOOTSTRAP))
ISLANDS2={in_case2(k):in_case2(v) for k,v in ISLANDS.items()}
METHODS2={in_case2(k):v for k,v in METHODS.items()}
OPTIMIZATIONS2={
    O21:METHODS2[O21],ISLANDS2[O21]:'单纯形变后的 SIESTA 自由边界计算。对照参考平衡，检查力残差、庞加莱截面和周期点位置。',
    O22:METHODS2[O22],ISLANDS2[O22]:'剖面调整后的 SIESTA 自由边界计算。对比三组终态的周期点分布，核验积分与插值误差。',
}
ANALYSES2={
    TRANSITION2:'连接参考平衡与方法二终态，逐点求解自洽电流和自由边界，跟踪失稳区的变化。',
    BOOTSTRAP2:'固定参考压强，改变温度和密度的比例，比较自举电流、磁剪切和气球模。',
}
NAV={PREP:[S,P,B,V],'Case1':[D,I,*OPTIMIZATIONS,*ANALYSES],'Case2':[D2,I2,*OPTIMIZATIONS2,*ANALYSES2],
     'Case3':[],'Case4':[D4,I4],'Case5':[],'Case6':[]}
TITLES={S:'剖面形状控制公式',P:'DESC 数值精度',B:'自由边界指标校准',V:'CFQS 真空场优化',D:'参考平衡 DESC',D2:'参考平衡 DESC',D4:'参考平衡 DESC',I:'参考平衡 SIESTA',I2:'参考平衡 SIESTA',I4:'参考平衡 SIESTA'}
TITLES.update({path:path.split('/')[-1] for path in OPTIMIZATIONS})
TITLES.update({path:path.rsplit('/',1)[-1] for path in ANALYSES})
TITLES.update({path:path.split('/')[-1] for path in (*OPTIMIZATIONS2,*ANALYSES2)})
COLS=['#2473a5','#7457a4','#148176','#bc4544','#c26a08','#69513c','#b03483']
bms=['%.1f%%'%(k/10) for k in range(2,15,2)]
def read(path):
    return json.loads((ROOT/path).read_text(encoding='utf8'))
def put(path,content):
    target=ROOT/path
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text('\n'.join(line.rstrip() for line in content.strip().splitlines())+'\n',encoding='utf8')
def crossings(values):
    return '  '.join(f'{x:.5f}' for x in values) or '—'
def check_column(aa,bb,v,check_resonances=False,grid_size=110,*,allow_empty=False):
    assert len(aa)==20 and len(bb)==22
    assert float(aa[0])==float(bb[0])==v['nominal_beta_pct']
    assert bb[13]==f"{v['min_mid']:.4f}–{v['max_mid']:.4f}"
    assert bb[20]==f"{v['nu_e05']:.4f} / {v['nu_i05']:.4f}"
    for r,den in enumerate((10,9,8,7),start=14):
        roots=v['roots'][f'4/{den}']
        if den!=7: assert bb[r]==crossings(roots)
        assert all(0<=x<=1 for x in roots)
        if check_resonances:
            assert all(x<.2 or x>.9 for x in roots)
            assert not v['min_mid']<=4/den<=v['max_mid']
    assert v.get('grid_size',41)==grid_size
    assert 0<=v['unstable']==len(v['rho_unstable'])<=v['visible']<=grid_size
    if v['visible']:
        assert (v['peak_lambda']>0)==bool(v['unstable'])
    else:
        assert allow_empty and v['peak_lambda'] is None and v['rho_peak_lambda'] is None
    assert max(float(aa[j]) for j in (18,19))<=v['redl_81_and_161_max_pct']+1e-10

def reference_data(path):
    aa,bb,scans=[read(path+'/'+name+'.json') for name in ('table1','table2','scan')]
    assert len(aa)==20 and len(bb)==22 and aa[0]==bb[0] and all(len(r)==len(bms) for r in aa+bb)
    assert [f'{float(x):.1f}%' for x in aa[0]]==bms
    assert [v['nominal_beta_pct'] for v in scans]==list(map(float,aa[0]))
    for col_a,col_b,v in zip(zip(*aa),zip(*bb),scans):
        check_column(col_a,col_b,v,check_resonances=True,allow_empty=(path==D4))
    return aa,bb,scans

a,b,scan=reference_data(D)
ref_spectra=read(D+'/ballooning.json')
assert [x['case'] for x in ref_spectra]==['b%02d'%i for i in range(2,15,2)]
for curve,stats in zip(ref_spectra,scan):
    bal.check_spectrum(curve,stats)
for row_data in (a[1],b[17],b[18]):
    assert all(float(x)<float(y) for x,y in zip(row_data,row_data[1:]))

AUXILIARY_RESONANCES={
    'extra':('2/6','4/11','8/19','6/14','6/13','8/17','8/15','6/11','3/5','4/6','3/4','4/5','5/6'),
    'high':('6/7','8/9','10/11'),
}

def check_extra_roots(v):
    # These surfaces are diagnostics only. A crossing in the middle region is allowed.
    for group,levels in AUXILIARY_RESONANCES.items():
        roots=v[group+'_roots']
        assert set(roots)==set(levels)
        assert all(x==sorted(x) and all(0<=r<=1 for r in x) for x in roots.values())
        inside={k for k,x in roots.items() if any(.2<=r<=.9 for r in x)}
        assert sorted(inside)==sorted(v[group+'_mid_crossings'])
        assert 0<=v[group+'_root_error']<1e-7
        if not any(roots.values()):
            assert v[group+'_root_error']==0

def checked_reference(path):
    series=reference_data(path)
    spectra=read(path+'/ballooning.json')
    assert [x['case'] for x in spectra]==['b%02d'%i for i in range(2,15,2)]
    aa,bb,scans=series
    for curve,stats in zip(spectra,scans):
        bal.check_spectrum(curve,stats,allow_empty=(path==D4))
        bal.check_outer(curve,case2_schedule=(path==D2))
        if path==D4:
            check_extra_roots(stats)
    assert all(0<float(x)<float(y) for x,y in zip(aa[1],aa[1][1:]))
    chords=zip(*(v['chord_ne_1e19'] for v in scans))
    assert all(len(v['chord_ne_1e19'])==2 for v in scans)
    for row in (bb[17],bb[18],*chords):
        assert all(0<float(x)<=float(y) for x,y in zip(row,row[1:]))
        if path==D2:
            assert all(float(x)<float(y) for x,y in zip(row,row[1:]))
    for a_col,b_col,v in zip(zip(*aa),zip(*bb),scans):
        assert max(float(a_col[k]) for k in (7,11,14,17)) < 1
        assert abs(float(a_col[1])/float(a_col[0])-1)<=.008
        assert 0<float(b_col[12])<1 and 0<float(b_col[21])<=100 and float(b_col[19])>1e-5
        assert .01<=v['nu_e05']<=1 and .01<=v['nu_i05']<=1
        assert 0<=v['redl_81_and_161_max_pct']<=.45
        assert v['ripple_refinement_pct']>=0
    return series,spectra

case2_reference,case2_spectra=checked_reference(D2)
case4_reference,case4_spectra=checked_reference(D4)
siesta1=ReferenceScan(ROOT,I,D,(a,b,scan),bms,ISLANDS)
siesta2=ReferenceScan(ROOT,I2,D2,case2_reference,bms,ISLANDS2)
siesta4=ReferenceScan(ROOT,I4,D4,case4_reference,bms)
assert list(siesta4.points)==[f'b{i:02d}' for i in range(2,15,2)]
ISLAND_ROOTS=(*ISLANDS.values(),*ISLANDS2.values())
SIESTA_ROOTS=(I,I2,I4,*ISLAND_ROOTS,CURRENT_ISLANDS)

def method_data(path):
    data=read(path+'/result.json')
    check_column(data['a'],data['b'],data['scan'],grid_size=110)
    assert data['scan']['nominal_beta_pct']==scan[-1]['nominal_beta_pct']==1.4
    assert all(abs(float(data[k])-.01)<1e-8 for k in ('eta_n','eta_T'))
    extra=data['checks']=read(path+'/checks.json')
    q=data['scan']
    curve=data['spectrum']=read(path+'/ballooning.json')
    assert curve['case']==('M1' if path==O1 else 'M2')
    bal.check_spectrum(curve,q)
    bal.compare_surfaces(ref_spectra[-1],curve,extra)
    refcheck=extra['line_refinement']
    assert refcheck['num_zeta']==24001 and refcheck['zeta0_points']==33
    assert len(refcheck['rho'])==18 and max(refcheck['lambda_subset'])<0
    assert refcheck['rho_check']==[.5,.625,.725,.975]
    assert extra['Phi_order']==12 and abs(float(data['b'][11])-extra['Gsheet_A'])<1e-9
    assert float(data['b'][12])<1 and 0.5<q['min_mid']<=q['max_mid']<4/7
    assert all(.2<=x<=.9 for rs in extra['mid_crossings'].values() for x in rs)
    assert set(extra['mid_crossings'])=={'8/15','6/11'}
    assert all(abs(x-y)<1e-11 for x,y in zip(extra['profile_ratios'],(.01,.01,.0001)))
    assert q['redl_81_and_161_max_pct']<=.45
    assert all(max(extra['boundary_max_pct'][g])<1. for g in ('128','192'))
    assert max(float(data['a'][7]),1000*extra['force43'])<1
    if path==O1:
        assert all(abs(float(data['b'][j])-float(b[j][-1]))<1e-8 for j in (17,18))
    return data
results={path:method_data(path) for path in METHODS}
results.update({path:study.method_data(site_api,path) for path in METHODS2})
bal.check_transition(read(TRANSITION+'/path.json'),ref_spectra[-1],results[O2]['spectrum'])

def link(path,label=None,frag=''):
    title=label or TITLES.get(path,path)
    return f'<a href="{prefix}{path}/index.html{frag}">{title}</a>'
def nav():
    def item(path):
        nested=path in SIESTA_ROOTS and here.startswith(path+'/')
        mark=' aria-current="page"' if here==path or nested else ''
        return f'<a{mark} href="{prefix}{path}/index.html">{path.split("/")[-1]}</a>'
    def section(group,children):
        items='<ul>'+''.join('<li>'+item(c)+'</li>' for c in children)+'</ul>' if children else ''
        return '<section><h2>'+item(group)+'</h2>'+items+'</section>'
    return ''.join(section(g,c) for g,c in NAV.items())
def h(k,t):return f'<h2 id="{k}">{t}</h2>'
def sub(t):return '<h3>'+t+'</h3>'
def para(t):return '<p>'+t+'</p>'
def note(t):return '<p class="book-note">'+t+'</p>'
def items(*r):return '<ul>'+''.join('<li>'+v+'</li>' for v in r)+'</ul>'
def toc(*rows):
    return '<nav class="list-of-links" aria-label="本页小节">'+''.join(f'<a href="#{i}">{t}</a>'for i,t in rows)+'</nav>'
def io_index(*groups):
    """Group section destinations in reading order. @ prefixes a relative site URL."""
    rows=[]
    for label,entries in groups:
        links=[]
        for key,caption in entries:
            url=key[1:] if key.startswith('@') else '#'+key
            links.append(f'<a href="{esc(url)}">{caption}</a>')
        if links:
            rows.append(f'<div class="io-row"><span class="io-label">{esc(label)}</span>'
                        '<div class="io-links">'+''.join(links)+'</div></div>')
    return '<nav class="io-index" aria-label="本页索引">'+''.join(rows)+'</nav>'
def grid(head,rows,label,nums=False):
    s=f'<div class="table-scroll" role="region" aria-label="{label}" tabindex="0"><table'+(' class="data-matrix"'if nums else '')+'><thead><tr>'
    s+=''.join(f'<th scope="col">{t}</th>' for t in head)+'</tr></thead><tbody>'
    for row in rows:
        assert len(row)==len(head),(label,row)
        s+='<tr><th scope="row">'+str(row[0])+'</th>'+''.join('<td>'+str(t)+'</td>' for t in row[1:])+'</tr>'
    return s+'</tbody></table></div>'
def matrix(source,rows,label,columns=None):
    values=[]
    for r,t,fmt in rows:
        cells=source[r]
        if fmt is not None:cells=[format(float(x),fmt).replace('-','−') for x in cells]
        else:cells=[esc(str(x)).replace('  ','<br>') for x in cells]
        values.append([t,*cells])
    if columns is None:columns=['名义 ⟨β⟩',*[f'<span style="color:{c}">{v}</span>' for c,v in zip(COLS,bms)]]
    return grid(columns,values,label,True)
def figure(name,label,desc='',at=None,home=False):
    p=(at or here)+'/'+name+'.png'
    w,hg=struct.unpack('>II',(ROOT/p).read_bytes()[16:24])
    ref=prefix+p
    caption='<span id="spotlight-caption">'if home else '<span>'
    uid=' id="spotlight"'if home else ''
    load='eager' if home else 'lazy'
    return (f'<figure{uid}><figcaption>{caption}{label}</span><a href="{ref}" target="_blank" rel="noopener">原图 ↗</a></figcaption>'
            f'<a class="magnify" aria-label="放大图片" href="{ref}"><img src="{ref}" alt="{esc(desc or label)}" width="{w}" height="{hg}" loading="{load}"></a></figure>')
def gallery(*figs,kind=''):
    return '<div class="gallery '+kind+'">'+''.join(figure(*f) for f in figs)+'</div>'
def transport_plots(folder=''):
    qa=(folder+'qa','QA 误差 f<sub>B</sub>（对数纵轴）','QA 误差 f_B 随 ρ 的变化，对数纵轴')
    ripple=(folder+'ripple','有效波纹度 ε<sub>eff</sub>（对数纵轴）','有效波纹度 ε_eff 随 ρ 的变化，对数纵轴')
    return gallery(ripple,qa) if here==V else gallery(qa,ripple)
def directory(rows):
    return '<dl class="directory">'+''.join(f'<dt>{link(k)}</dt><dd>{v}</dd>'for k,v in rows)+'</dl>'
def tag(n,*v):return '<'+n+'>'+''.join(v)+'</'+n+'>'
def mi(s):return tag('mi',s)
def mo(s):return tag('mo',s)
def mn(s):return tag('mn',str(s))
def txt(s):return tag('mtext',s)
def bold(s):return '<mi mathvariant="bold">'+s+'</mi>'
def row(*v):return tag('mrow',*v)
def frac(u,v):return tag('mfrac',row(u),row(v))
def low(u,v):return tag('msub',u,v)
def sup(u,v):return tag('msup',row(u),row(v))
def absval(u):return row(mo('|'),u,mo('|'))
def br(u):return row(mo('('),u,mo(')'))
def eq(*expressions):
    c='equation compact' if len(expressions)>1 else 'equation'
    return f'<div class="{c}" tabindex="0">'+''.join('<math xmlns="http://www.w3.org/1998/Math/MathML" display="block">'+row(v)+'</math>' for v in expressions)+'</div>'
def av(u):return low(row(mo('⟨'),u,mo('⟩')),mi('V'))
E=mo('=');minus=mo('−');mu=low(mi('μ'),mn(0));rho=mi('ρ');eta=mi('η')
def home():
    def line(i):
        return ('n₀ %.3f × 10¹⁹ m⁻³　T₀ %.3f keV&#10;轴上平均场强 %.4f T　环径比 %.4f'
                %(float(b[17][i]),float(b[18][i]),float(a[5][i]),float(a[3][i])))
    buttons=''.join(f'<button type="button" data-beta="{v}" data-image="{D}/section-b{2*i+2:02d}.png" data-reading="{line(i)}" aria-pressed="{str(i==6).lower()}">{v}</button>' for i,v in enumerate(bms))
    return (para('在固定 CFQS 线圈位置的条件下，研究温度与密度剖面、自举电流和磁面几何对低比压平衡的影响。以真空场为起点，对自由边界平衡进行校准，并在相同的数值精度下比较不同工作点。')
      +'<div class="index-grid"><div class="index-text"><h2 class="rule">数据准备</h2>'
      +directory(prep_rows())+'<h2 class="rule">Case1</h2>'+directory([(D,'从 0.2% 到 1.4%，七个工作点的密度与温度均逐点升高。比较碰撞率、有理面位置、自由边界残差和局部稳定性。'),(I,'查看 '+siesta1.label+' 的自由边界计算、力平衡、压强、电流和终态庞加莱截面。')])
      +sub('1.4% 比压下的气球模优化与磁岛分析')+directory(OPTIMIZATIONS.items())
      +sub('1.4% 比压下的剖面、自举电流与磁岛分析')+directory(ANALYSES.items())
      +'<h2 class="rule">Case2</h2>'+directory([(D2,'在相同的七个名义比压下，采用四次幂温密剖面，比较自由边界平衡、旋转变换与局部理想气球模。'),
        (I2,'查看 '+siesta2.label+' 的自由边界计算、力残差、压强与电流剖面、终态庞加莱截面和周期轨道。')])
      +sub('1.4% 比压下的两种优化')+directory(OPTIMIZATIONS2.items())
      +sub('1.4% 比压下的剖面与电流扫描')+directory(ANALYSES2.items())
      +'<h2 class="rule">Case4</h2>'+directory([(D4,'采用边缘梯度为零的温密剖面。比较七个比压点的自举电流、旋转变换、自由边界残差与局部稳定性。'),
        (I4,'查看七点的 SIESTA 自由边界计算、剖面变化、终态庞加莱图及周期轨道的步长与插值复核。')])
      +'</div><aside aria-label="切换 Case1 工作点"><div class="switcher" role="group" aria-label="名义体平均比压">'+buttons+'</div>'
      +figure('section-b14','磁面截面 · ⟨β⟩ = 1.4%','Case1 两个环向位置的有限比压与真空磁面',D,True)
      +f'<p id="spotlight-values" class="selected-values" aria-live="polite">{line(6)}</p></aside></div>')
def prep_rows():
    return [(S,'用三个参数生成六组温度与密度剖面，并由两组分压强得到总压强形状。'),
            (P,'统一平衡、面电流势与后处理的分辨率，区分优化目标与验收时的局部归一化。'),
            (B,'对 CFQS 真空场与 NCSX 有限比压算例，分别在同一边界上比较 VMEC 和 DESC。'),
            (V,'比较有效波纹度、准轴对称误差、磁井和 Boozer 场强，并查看原版线圈真空场的庞加莱图。')]
def prep():
    return para('先确定各组剖面的形状和精度，再用两个基准算例检验自由边界残差。真空场优化给出有限比压研究之前的磁场对照。')+directory(prep_rows())
def shape():
    fn=mi('F')+br(rho)
    expr=fn+E+eta+mo('+')+br(mn(1)+minus+eta)+sup(br(mn(1)+minus+sup(rho,mn(2)+mi('k'))),mi('q'))
    def ratio(x,at=rho):return frac(mi(x)+br(at),mi(x)+br(mn(0)))
    colors=['#1478c0','#b75e00','#008961','#d62747','#7740b5','#00869a']
    rows=[]
    for j,c in enumerate(colors):
        k=j%3+1;q=j//3+1
        rows.append([f'<span class="six" style="--tag:{c}">Case{j+1}</span>',k,q,'0.01',f'0.01 + 0.99 (1 − ρ<sup>{2*k}</sup>)'+('²' if q==2 else '')])
    return (para('六组参考剖面共用同一径向坐标 ρ = √s。这里 s = Ψ/Ψ<sub>edge</sub> 是归一化环向磁通，磁轴处 ρ = 0，末闭合磁面（LCFS）处 ρ = 1。')
      +h('definition','温度、密度与总压强')+eq(expr)
      +eq(ratio('n')+E+ratio('T')+E+fn,ratio('p')+E+sup(mi('F'),mn(2))+br(rho))
      +para('取电子与单电荷离子的密度相同、温度相同，即 n<sub>e</sub> = n<sub>i</sub> = n，T<sub>e</sub> = T<sub>i</sub> = T。若 n 以 m⁻³、T 以 eV 表示，总压强 p = 2enT，单位为 Pa。e 为元电荷。')
      +items('<strong>k 控制芯部平坦程度。</strong>固定 q 时，k 越大，剖面保持接近轴值的范围越宽。','<strong>q 控制边缘下降方式。</strong>固定 k 时，增大 q 会降低同一中间磁面上的归一化值。q = 1 时 F′(1) = −2k(1 − η)，q = 2 时 F′(1) = 0。','<strong>η 给出边缘与磁轴的比值。</strong>六组均取 η = 0.01。边缘密度和温度分别保留轴值的 1%，总压强保留轴值的 0.01%。')
      +h('cases','六组剖面参数')+grid(['算例','k','q','η','F(ρ)'],rows,'剖面参数')
      +para('六组均满足 F(0) = 1、F′(0) = 0，在 0 &lt; ρ &lt; 1 上单调递减。轴值 n(0) 与 T(0) 由各工作点决定。')
      +gallery(('shape','温度和密度的共同形状'),('pressure','总压强的归一化形状'))
      +note('这里的 q 是剖面指数。旋转变换另记为 ι，比较有理面时使用 |ι|。')
      +h('eta','方法二的边缘约束')
      +para('Case1 至 Case6 采用方法二调整剖面时，分别固定密度和温度的边缘与磁轴之比。每个比值都用该平衡自身的轴值计算。')
      +eq(ratio('n',mn(1))+E+mn('0.01'),ratio('T',mn(1))+E+mn('0.01'))
      +para('由于 p = 2enT，两项约束共同给出 p(1)/p(0) = 10⁻⁴。即使密度和温度在中间磁面上的归一化形状不同，这个关系仍成立。'))

def precision():
    Bi=low(bold('B'),txt('in'));Bo=low(bold('B'),txt('out'));K=bold('K');n=bold('n')
    B2=sup(absval(Bi),mn(2));Tt=B2+mo('+')+mn(2)+mu+low(mi('p'),mi('b'))
    grad=mo('∇')+sup(mi('B'),mn(2))
    fv=low(mi('f'),mi('V'))+E+frac(av(absval(bold('J')+mo('×')+bold('B')+minus+mo('∇')+mi('p'))),av(frac(absval(grad),mn(2)+mu)))
    bn=low(mi('r'),mi('n'))+E+frac(absval(n+mo('⋅')+Bo),absval(Bo))
    pt=low(mi('r'),mi('P'))+E+frac(absval(Tt+minus+sup(absval(Bo),mn(2))),Tt)
    amp=low(mi('r'),mi('K'))+E+frac(absval(mu+K+minus+n+mo('×')+br(Bo+minus+Bi)),absval(Bi))
    return (para('以下为 Case1 至 Case6 的统一精度和验收方法。已发布的历史计算以各结果页标明的采样数为准。基准环境为官方 DESC 0.17.4 与 JAX 双精度。平衡求解、优化目标的离散以及最终复核分别指定网格，避免把谱阶数当成采样点数。')
      +toc(('eq','平衡与面电流'),('residual','四项残差'),('redl','自举电流'),('post','剖面与稳定性'),('ballooning','气球模复核'))
      +h('eq','平衡与面电流势')
      +para('固定 CFQS 线圈的形状和位置，联合调整线圈电流、LCFS、总环向磁通、等离子体电流剖面和面电流势。每组参考平衡保持温密剖面形状，改变轴值以匹配目标体平均比压。')
      +grid(['对象','计算设置','复核或加密'],[
      ['平衡谱','傅里叶–泽尼克基底，L = M = N = 12','用 <code>is_nested</code> 在 49 个径向面、角分辨率 M = N = 48 检查磁面嵌套。'],
      ['体力平衡','<code>ForceBalance</code> 使用 37 阶 <code>ConcentricGrid</code>，不含轴','用 43 和 55 阶 <code>QuadratureGrid</code> 独立积分，表中报告 55 阶。'],
      ['面电流势','周期部分 M<sub>Φ</sub> = N<sub>Φ</sub> = 12','净环向面电流 I<sub>sheet</sub> = 0。净极向面电流 G<sub>sheet</sub> 参与安培环路约束。'],
      ['边界条件','<code>BoundaryError</code>，每场周期 44 × 44，精修可用 48 × 48','源网格与评估网格同步加密到 128 × 128 和 192 × 192。'],
      ['自举电流','QA–Redl，螺旋度 (1, 0)。49 个径向中点，M = N = 32','精修可用 65 个径向中点。最终以 81 面与 161 面复核。']],'平衡网格与复核方法')
      +para('Case1 的 1.0% 和 1.2% 两点在精修中使用 48 × 48 边界网格和 65 个 Redl 磁面，其余五点使用 44 × 44 和 49 面。七个点的验收网格相同。')
      +sub('电流与装置参数')
      +para('在本项目的电流方向约定下，线圈链接安匝给出的 G<sub>coil</sub> 与边界内侧的 G<sub>LCFS</sub> 相差一个面电流贡献。两者以 T·m 计，G<sub>sheet</sub> 以 A 计。')
      +eq(low(mi('G'),txt('coil'))+E+low(mi('G'),txt('LCFS'))+mo('+')+frac(mu+low(mi('G'),txt('sheet')),mn(2)+mi('π')))
      +para('有限比压参考点的真空标尺为 R₀ = 0.99421816 m、A = R₀/a = 4.32634497、G = 1.00001523 T·m。R₀、A 和 G<sub>LCFS</sub> 的相对偏差各不超过 0.15%，⟨β⟩ 相对于目标值的偏差不超过 0.8%。')
      +h('residual','四项平衡残差')
      +sub('体内力平衡')
      +eq(fv)
      +para('分子与分母分别取体积平均。两档求积网格都要求 f<sub>V</sub> &lt; 10⁻³。另列 LCFS 内侧的 f<sub>b</sub>，把分子和分母分别换成面积加权均方根后相除，作为补充诊断。')
      +sub('LCFS 磁场与总压跳跃')
      +para('外法向单位矢量记作 <b>n</b>。<b>B</b><sub>in</sub> 和 <b>B</b><sub>out</sub> 取同一位置的内外侧总磁场。外侧场包含线圈、等离子体体电流和面电流的贡献。真空侧压强取零，p<sub>b</sub> 为内侧边缘压强，<b>K</b> 为面电流密度。')
      +para('优化沿用 <code>BoundaryError</code> 的默认归一化。验收时从未缩放的三个残差中除去面积雅可比，再分别进行局部归一化。')
      +'<h4>法向场残差</h4>'+eq(bn)
      +'<h4>总压平衡残差</h4>'+eq(pt)
      +'<h4>面电流安培定律残差</h4>'+eq(amp)
      +para('三项各报告面积均值 ∫r dA / ∫dA、面积均方根 √(∫r² dA / ∫dA) 和采样最大值。两档网格上每一项的最大值均须低于 1%，表格采用 192 × 192 的结果。采样最大值不保证连续曲面上的严格上界。')
      +note('有限边缘压强允许内外场发生跳跃。安培残差检验面电流与场跳跃是否一致，不对面电流大小另设阈值。')
      +h('redl','自举电流与碰撞率')
      +para('采用 <code>BootstrapRedlConsistency</code> 的 QA 约定，比较平衡与 Redl 的磁面平均 ⟨<b>J</b>·<b>B</b>⟩。用二者差值的 L₂ 范数除以 Redl 的 L₂ 范数，分别沿 dρ 和 ds 做梯形积分。')
      +items('ρ = j/N<sub>r</sub>，j = 1, …, N<sub>r</sub>。两档 (N<sub>r</sub>, M, N) 取 (81, 64, 64) 和 (161, 56, 56)，高斯求积取 64 点，电流多项式为 12 阶。','四个相对 L₂ 残差均要求不超过 0.45%，结果表列出 161 面的两个值及四项中的最大值。','在 ρ = 0.5 直接读取 Redl 的电子与离子归一化碰撞率。角分辨率 M = N 依次取 64、80、96、128，采用 128 的结果。')
      +h('post','径向剖面与稳定性')
      +grid(['物理量','径向采样','计算与复核'],[
       ['温度、密度、压强、旋转变换','含轴和边缘的 81 点','M = N = 64。另用 401 点及样条定位 |ι| 的极值和共振面。'],
       ['环向体电流密度','162 点','M = N = 64，抽查 48。按 √g/R 加权计算薄壳平均 dI<sub>tor</sub>/dĀ。轴上取 I″(0)/Ā″(0) 的极限。'],
       ['QA 误差 f<sub>B</sub>','ρ = 0.05, 0.10, …, 1','Boozer 谱 M<sub>B</sub> = N<sub>B</sub> = 40，角分辨率 80。选 ρ = 0.30、0.60、1.00，用 48 阶谱和角分辨率 96 复核。'],
       ['有效波纹度 ε<sub>eff</sub>','与 QA 相同的 20 面','<code>effective ripple</code>，在相同三个磁面采用下表加密值。'],
       ['Mercier 判据','201 面','首面为 ρ = 0.0025，随后从 0.005 到 1，间隔 0.005。M = N = 64。'],
       ['局部理想气球模','110 面','三组径向网格合并去重。另在相同位置计算 Mercier 判据，单独复核窄峰。']],'后处理精度')
      +sub('有效波纹度的积分分辨率')
      +grid(['网格','场周期数','Y<sub>B</sub>','场线数','俯仰参数点数','积分点数','磁井容量'],[['常规','132','640','16','145','96','320'],['加密','176','768','24','177','112','448']],'有效波纹度',True)
      +bal.standard(site_api))

def calibration():
    cf=[['VMEC 自由边界','≈ 2.0 × 10⁻²','0.619073','1.311412','0.782818'],
        ['DESC 固定边界','1.291 × 10⁻⁴','0.635953','1.346922','0.797890'],
        ['DESC 降低真空残余电流','2.274 × 10⁻⁴','0.635719','1.346911','0.797578']]
    nc=[['VMEC 自由边界','≈ 2.2 × 10⁻²','0.172221','0.221800','0.318444'],
        ['DESC 固定边界','2.461 × 10⁻³','0.282169','0.330387','0.386318']]
    summary=['内侧平衡','f<sub>V</sub>','法向场 (%)','总压 (%)','安培 (%)']
    def bounds(rows):
        res=[]
        for key,pairs in zip(['法向场','总压','安培'],rows):
            res.append([key+' · RMS',*[p[0] for p in pairs]])
            res.append([key+' · 峰值',*[p[1] for p in pairs]])
        return res
    return (para('分别在 CFQS 真空场与 NCSX 有限比压位型上，保留 VMEC 自由边界平衡的 LCFS 和外部线圈。第一行取 WOUT 原场，第二行取同一 LCFS 上 DESC 以 (L, M, N) = (12, 12, 12) 固定边界重解的场。这样可以检查边界几何相同时，内侧场及其产生的外侧场有多大差别。')
      +note('各装置的首表列出无量纲体力残差和三项边界残差的面积均值，次表给出三项边界残差的面积均方根与采样峰值。VMEC 的 f<sub>V</sub> 为 WOUT 谱重建估计。'+link(P,'四项指标定义','#residual'))
      +h('cfqs','CFQS 真空场')
      +para('采用 <code>wout_cfqs_free.nc</code>，NS = 128、MPOL = 8、NTOR = 4。真空对照取面电流密度 K = 0，保留数值平衡中的残余体电流。第三行是在同一边界上进一步减小残余体电流的 DESC 解。')
      +grid(summary,cf,'CFQS 四指标',True)
      +grid(['残差 (%)','VMEC','DESC','DESC 降低残余电流'],bounds([
        [('0.759516','2.792105'),('0.782100','2.774789'),('0.781698','2.754729')],
        [('1.588220','5.652501'),('1.625345','5.636253'),('1.625360','5.638592')],
        [('0.903190','3.133291'),('0.921697','3.190465'),('0.921365','3.191283')]]),'CFQS 边界统计',True)
      +para('三组法向场均值在 0.62% 至 0.64% 之间，峰值约为 2.8%。降低残余体电流后，法向场峰值只降低约 0.020 个百分点。同一边界上的真空场匹配误差仍然存在。')
      +h('ncsx','NCSX 有限比压平衡')
      +para('采用 HINT 算例的 <code>wout_ncsx_c09r00_free_nonnegative.nc</code>，NS = 99、MPOL = 11、NTOR = 6。保留 78 根有源线圈及其实际电流。外侧场包含等离子体和面电流的贡献。')
      +para('从 WOUT 内侧场与 NESTOR 真空侧场的跳跃得到面电流，用曲面度规投影到无散分量。两行均使用这份相同的面电流，以固定界面电流这一条件。DESC 行没有针对自身边界跳跃独立拟合面电流。')
      +grid(summary,nc,'NCSX 四指标',True)
      +grid(['残差 (%)','VMEC','DESC'],bounds([
        [('0.225314','0.965609'),('0.360197','1.351617')],
        [('0.290941','1.124744'),('0.436304','1.998827')],
        [('0.383602','1.592206'),('0.463465','1.745452')]]),'NCSX 边界统计',True)
      +para('固定边界重解后，法向场面积均值增加约 0.110 个百分点，峰值增加约 0.386 个百分点。有限比压下，仅复现 LCFS 形状不能保证各项场跳跃一致。')
      +h('evaluation','如何比较这些数值')
      +items('<strong>边界采样。</strong>采用官方 DESC 0.17.4 复核存量场数据。每场周期在 384 × 384 个相同位置评估，虚拟套壳源网格在 CFQS 为 192 × 192，在 NCSX 为 384 × 384。WOUT 的边界场由最外两个半网格点外推。','<strong>体力积分。</strong>DESC 取 55 阶求积。VMEC 直接从 WOUT 的几何、磁场、压强和带符号雅可比的电流谱重建全域体积分，保留 Nyquist 谱。每场周期用 128 × 128 个角度点，每个 s 区间用 4 点高斯积分。','<strong>估计精度。</strong>改变径向差分、插值和端区处理，CFQS 的 f<sub>V</sub> 约为 0.01976–0.02011，NCSX 约为 0.02197–0.02234。这是后处理敏感性范围，未检验 VMEC 平衡随谱阶数的收敛。')
      +'<details><summary>WOUT 体力残差的重建方法</summary>'
      +para('使用 VMEC 的 (s, u, v) 坐标，s 为归一化环向磁通。谱相位取 mu − x<sub>n</sub>v，x<sub>n</sub> 已含场周期数。由 <code>rmnc</code>、<code>zmns</code> 构造几何基矢，雅可比 𝒥 保留符号。')
      +para('取 C<sup>i</sup> = 𝒥J<sup>i</sup>。切向的 C<sup>u</sup>、C<sup>v</sup> 由 <code>currumnc</code>、<code>currvmnc</code> 给出，法向 C<sup>s</sup> = (∂<sub>u</sub>B<sub>v</sub> − ∂<sub>v</sub>B<sub>u</sub>)/μ₀。将全网格压强和电流、半网格磁场谱沿 s 分片三次插值，奇数 m 的几何与场量先提取 √s 因子。')
      +para('由 J × B − ∇p 的协变分量和磁压梯度，分别计算两个矢量模的体积分后相除。改变端区外推和径向电流构造方式，按完整体积重新积分，得到上列敏感性范围。')+'</details>'
      +note('此处检验的是已存平衡与外部线圈的相容性。WOUT 重建值与 VMEC 迭代日志中的力误差定义不同。两种离散表示也不同，不能据此对求解器精度排序。'))

def vacuum():
    coeff=sup(absval(low(mi('B'),row(mi('m'),mi('n')))),mn(2))
    fB=low(mi('f'),mi('B'))+E+tag('msqrt',frac(low(mo('∑'),row(mi('m'),mo(','),mi('n'),mo('≠'),mn(0)))+coeff,low(mo('∑'),row(mi('m'),mo(','),mi('n')))+coeff))
    return (para('用有效波纹度衡量新经典输运，替代直接降低准轴对称（QA）误差的目标。优化后，外缘有效波纹度降低约 33%，LCFS 的 QA 误差只降低约 2.4%。两项指标的径向变化并不同步。')
      +io_index(('输入',[('input','原版线圈与装置约束')]),
                ('计算',[('search','优化目标与复核方法')]),
                ('零维参数',[('device','几何与法向场')]),
                ('一维剖面',[('ripple','有效波纹度与 QA'),('well','磁井与旋转变换')]),
                ('二维截面',[('sections','磁面几何'),('boozer','LCFS 的 Boozer 场强')]),
                ('庞加莱图',[('poincare','原版 CFQS 真空场')]))
      +h('input','原版线圈与装置约束')
      +para('固定线圈几何，允许调整线圈电流、LCFS 和总环向磁通。约束大半径 R₀、环径比 A 和环向场参数 G 接近原版真空场，要求大部分磁面具有正磁井，法向场面积均值与峰值均不超过原版。')
      +h('search','优化目标与复核方法')
      +para('优化搜索采用 VMEC 自由边界平衡与 NEO。以 ρ = 0.30、0.55、0.75、0.95 附近四个磁面上 ε<sub>eff</sub><sup>3/2</sup> 的算术平均值排序。随后用 DESC 对选中边界重解平衡，并用官方 0.17.4 的后处理复核。两套计算各自与本程序的原版结果比较。')
      +grid(['四面平均 ε<sub>eff</sub><sup>3/2</sup>','原版','优化后','相对变化'],[
      ['VMEC + NEO','8.59482 × 10⁻⁵','6.46436 × 10⁻⁵','−24.79%'],
      ['DESC 复核','4.49285 × 10⁻⁵','3.48647 × 10⁻⁵','−22.40%']],'四个目标磁面的输运指标',True)
      +para('NEO 取最接近目标半径的半网格点，DESC 取指定半径。两者给出的绝对值不同，但在各自的计算中平均值均下降。四面平均仅代表所选磁面的有效波纹度指标。')
      +h('device','几何与法向场')
      +grid(['物理量','原版真空场','优化真空场'],[
       ['R₀ (m)','0.995924','0.995961'],['A','4.343888','4.344025'],['G (T·m)','1.0016648','1.0016636'],
       ['法向场面积均值 (%)','0.635719','0.634648'],['法向场采样峰值 (%)','2.754729','2.326516']],'真空装置约束',True)
      +para('本表使用真空优化当时的标尺。有限比压参考平衡的装置标尺见'+link(P,'平衡与面电流势','#eq')+'。')
      +h('ripple','有效波纹度与准轴对称误差')
      +para('下表和优化前后的对比图采用 DESC 复核结果。QA 误差取 Boozer 场强谱中非轴对称谐波的二范数与全谱二范数之比。分母包含常数项 B₀₀，n 是环向模数。')
      +eq(fB)
      +grid(['量','原版','优化后','相对变化'],[
      ['ε<sub>eff</sub>，ρ = 0.55','0.00066576','0.00074632','+12.10%'],
      ['ε<sub>eff</sub>，ρ = 1','0.00299717','0.00199700','−33.37%'],
      ['f<sub>B</sub>，ρ = 0.50','0.01052207','0.01058532','+0.60%'],
      ['f<sub>B</sub>，ρ = 1','0.03079239','0.03005878','−2.38%']],'真空场对照',True)
      +transport_plots()
      +para('在四个目标磁面中，仅 ρ = 0.95 处的有效波纹度下降。放到 20 个等间隔磁面上看，改善集中在 ρ = 0.80–1.00，另有 ρ = 0.20 和 0.25 两点下降。用四面平均值判断整个截面的输运会掩盖中间区域的回升。')
      +h('well','磁井与旋转变换')
      +para('真空场采用 DESC 的 <code>magnetic well</code>。当压强梯度为零时，W = V (d⟨B²⟩/dρ) / [(dV/dρ) ⟨B²⟩]，其中 V 是磁面包围的体积。两组平衡在全部离轴采样点的磁井均为正，边缘磁井由 2.275% 降至 1.700%。磁井减弱，不能单凭其符号判定完整 MHD 稳定性。')
      +gallery(('well','磁井 W'),('iota','旋转变换 ι'))
      +h('sections','原版与优化后的磁面截面')
      +gallery(('sections','两个环向位置的磁面截面','蓝线为原版，红线为优化结果。左侧为半个场周期，右侧为零环向角。'),kind='one narrow')
      +h('boozer','LCFS 的 Boozer 场强')
      +para('两幅图采用相同的色标和角度方向。横向覆盖一个场周期，强场在 θ<sub>B</sub> ≈ π 附近。蓝色为弱场，红色为强场。')
      +gallery(('boozer-reference','原版真空场'),('boozer-optimized','优化真空场'))
      +note('两组场强等值线仍以近水平结构为主，LCFS 的非轴对称谱占比均约为 3%。这一结果未显示明显偏离 QA、转向环向全向性（TO）或分段全向性（pwO）的趋势。仅凭等值线外观不能判定全向性。')
      +h('poincare','原版 CFQS 真空场的庞加莱图')
      +para('按原版 <code>input.cfqs_free</code> 的 EXTCUR 设置，16 根模块化线圈的电流均为 −313 kA，TF 和 PF 电流为零。用 DESC 0.17.4 对 <code>coils.cfqs</code> 的原始线段作毕奥–萨伐尔求和，再用 <a href="https://desc-docs.readthedocs.io/en/latest/api_fields.html">field_line_integrate</a> 直接追踪真空磁力线。')
      +para('在 φ = 0°、Z = 0 的外侧中平面上，从 R = 1.229 到 1.325 m 每隔 2 mm 取一个起点。49 条磁力线各追踪 2 048 个场周期（1 024 个完整环向圈），每个截面每场周期记录一次交点。散点颜色表示起点的 R。')
      +gallery(('poincare','原版真空场 · 庞加莱截面、LCFS、磁轴与真空室壁','原版 CFQS 真空场在 0°、22.5°、45°、67.5°、90° 的磁力线交点。红实线为 VMEC LCFS，灰蓝虚线为原始真空室壁，空心圆和红色加号分别标出 VMEC 磁轴和追踪磁轴。'),kind='siesta-plots')
      +para(f'红色实线与深蓝空心圆分别标出原版 VMEC 自由边界平衡（<code>wout_cfqs_free.nc</code>）的 LCFS 和磁轴。灰蓝虚线按<a href="{prefix}{I}/b02/data/vacuum_vessel.txt">真空室原始傅里叶系数</a>绘制，保留设计尺寸。')
      +para('红色加号为线圈真空场单周期返回映射的磁轴固定点。五个截面上，它与 VMEC 磁轴的距离为 0.26–0.75 mm，两个标记在图中近乎重合。')
      +para('在原版 MGRID 的 7 680 个网格点核对磁场矢量，相对差的均方根为 2.01 × 10⁻⁷。将积分的相对和绝对容差从 10⁻¹⁰、10⁻¹² 收紧到 10⁻¹¹、10⁻¹³ 后，五个截面上 501 760 对交点的最大位移为 5.81 μm。图中采用较严容差的结果。')
      +note('VMEC 的 LCFS 仅作几何对照。最外一组落点取决于所选起点，不能据此确定线圈真空场的最外闭合磁面或排除采样间隙中的小磁岛。'))
def method_summary():
    def series(path):
        d=results[path]
        s=d['scan']
        return [f"{s['unstable']} / {s['visible']}",d['b'][13],f"{float(d['a'][7]):.4f}",
                f"{s['redl_81_and_161_max_pct']:.4f}",f"{d['checks']['QA_edge'][1]:.5f}"]
    ref=[f"{scan[-1]['unstable']} / {scan[-1]['visible']}",b[13][-1],f"{float(a[7][-1]):.4f}",
         f"{scan[-1]['redl_81_and_161_max_pct']:.4f}",f"{results[O1]['checks']['QA_edge'][0]:.5f}"]
    names=['气球模不稳定面数 / 有效面数','中间区域 |ι|','体力 f<sub>V</sub> (10⁻³)','Redl L₂ 四项最大值 (%)','LCFS 的 QA 误差 f<sub>B</sub>']
    return grid(['指标',link(D,'参考平衡','#stability'),link(O1,'方法一'),link(O2,'方法二')],
                list(zip(names,ref,series(O1),series(O2))),'Case1 气球模优化对比',True)

def case1_outcome():
    first=scan[-1]
    count=first['unstable']
    if all(d['checks']['valid_after']==count and max(d['checks']['lambda_optimized'])<0
           and d['scan']['unstable']==0 for d in (results[O1],results[O2])):
        return (f"参考平衡有 {first['visible']} 个有效面，{count} 个面出现正值。"
                f"这 {count} 个面在两种优化后均保留在有效区间内，本征值全部转负。"
                "两种终态的其他有效采样面也未检出正值。")
    return '各终态按各自的 Mercier 有效面判断，原失稳区域的对应关系见各方法的复核表。'

def case1():
    return (para('Case1 的参考剖面取 k = 1、q = 1、η = 0.01。温度和密度都按 1 − 0.99ρ² 变化，总压强形状为 (1 − 0.99ρ²)²。')
       +io_index(('输入',[('input','温密剖面与工作点')]),
                 ('参考平衡',[('desc','DESC 自由边界平衡'),('siesta','SIESTA 与磁场拓扑')]),
                 ('优化与分析',[('optimization','两种气球模优化与磁岛分析'),('analyses','剖面过渡、自举电流与磁岛')]))
       +h('input','参考剖面与比压扫描')
       +para('七个工作点按名义体平均比压排列，间隔 0.2 个百分点。各点先用 DESC 求解自由边界平衡，再以对应的线圈电流和等离子体平衡作为 SIESTA 的输入。')
       +h('desc','参考平衡 DESC')
       +para('七个工作点的芯部密度由 1.020 × 10¹⁹ 升至 3.669 × 10¹⁹ m⁻³，芯部温度由 0.632 升至 1.208 keV。选择名义体平均比压可直接查看对应的磁面截面。')
       +'<nav class="list-of-links" aria-label="截面位置">'+''.join(link(D,bm,f'#b{2*i+2:02d}') for i,bm in enumerate(bms))+'</nav>'
       +directory([(D,'查看温密变化、有理面筛查、平衡参数、线圈电流、残差与九项径向剖面。')])
       +h('siesta','参考平衡 SIESTA')+directory([(I,'按名义体平均比压选择工作点。'+siesta1.label+' 采用同一真空室几何。各点分别给出残差、剖面与终态磁场拓扑。')])
       +h('optimization','1.4% 比压下的气球模优化与磁岛分析')
       +para('两种方法从同一个 DESC 参考平衡出发。方法一固定温密剖面，方法二允许调整剖面。下表采用相同的 110 面径向网格，仅统计 Mercier 判据为正的磁面。')
       +directory(OPTIMIZATIONS.items())
       +method_summary()
       +para('中间区域指 0.2 ≤ ρ ≤ 0.9。'+case1_outcome())
       +bal.overview(site_api,ref_spectra[-1],[results[k]['spectrum'] for k in (O1,O2)])
       +para('加密网格集中在参考平衡的失稳区内，面数占比不能直接衡量径向宽度。方法一同时调整了等离子体电流与总磁通，不能将致稳效果单独归因于边界形变。')
       +h('analyses','以 1.4% 参考平衡为起点的两项分析')
       +directory(ANALYSES.items())
       +para('两项分析都比较独立的静态平衡。第二项为 M3D-C1 非线性模拟准备初始条件，局部本征值本身不能判断非线性饱和。'))

def desc_tables(aa,bb,scans):
    """Share column units and precision across the scan and two-point comparisons."""
    slots=[(1,'实际 ⟨β⟩ (%)','.5f'),(2,'R₀ (m)','.6f'),(3,'A = R₀/a','.6f'),(4,'G<sub>LCFS</sub> (T·m)','.7f'),(5,'磁轴平均 |B| (T)','.6f'),(6,'总环向磁通 Ψ (Wb)','.6f')]
    force=[(7,'体力 f<sub>V</sub> (10⁻³)','.4f'),(8,'LCFS 内侧 f<sub>b</sub> (10⁻³)','.4f')]
    for j,n in enumerate(('法向场','总压','安培')):
        for k,s in enumerate(('均值','RMS','峰值')): force.append((9+3*j+k,n+' · '+s+' (%)','.4f'))
    force.extend([(18,'Redl L₂，dρ (%)','.4f'),(19,'Redl L₂，ds (%)','.4f')])
    diagnostics=aa+[[v['redl_81_and_161_max_pct'] for v in scans]]
    force.append((20,'Redl L₂，四项最大值 (%)','.4f'))
    resonances=bb+[[crossings(v['roots']['4/7']) for v in scans]]
    precision='.5f' if scans[0].get('grid_size')==110 else '.3f'
    stability=[[str(v['visible']) for v in scans],[str(v['unstable']) for v in scans],
               [f"{v['peak_lambda']*1e3:.5f}".replace('-','−') if v['visible'] else '—' for v in scans],
               [format(v['rho_peak_lambda'],precision) if v['visible'] else '—' for v in scans]]
    stability_rows=[(0,'有效面数',None),(1,'不稳定面数',None),
                    (2,'λ<sub>max</sub> 峰值 (10⁻³)',None),(3,'峰值处 ρ',None)]
    groups=['MC1','MC2','MC3','MC4','TFC10','TFC32','TFC70','IVPFC1','IVPFC2','OVPFC3']
    currents=[(i+1,g+' (kA)','+.4f') for i,g in enumerate(groups)]+[(11,'G<sub>sheet</sub> (A)','+.3f')]
    iota=[(12,'全域 max |ι|','.6f'),(13,'中间区域 |ι|',None),(14,'ρ，|ι| = 4/10',None),(15,'ρ，|ι| = 4/9',None),(16,'ρ，|ι| = 4/8',None),(22,'ρ，|ι| = 4/7',None)]
    op=[(17,'n<sub>e</sub>(0) (10¹⁹ m⁻³)','.5f'),(18,'T<sub>e</sub>(0) (keV)','.5f'),(19,'两组分最小 ν<sub>∗</sub>','.6f'),(20,'ν<sub>∗e</sub> / ν<sub>∗i</sub>，ρ = 0.5',None),(21,'最大弦均密度 / Sudo (%)','.3f')]
    return {'parameters':(aa,slots,'平衡参数'),'residual':(diagnostics,force,'力平衡、边界与自举电流残差'),
            'coils':(bb,currents,'线圈电流和净极向面电流'),'operating':(bb,op,'温密比例、碰撞率与密度限值'),
            'iota':(resonances,iota,'有理面穿越位置'),'stability':(stability,stability_rows,'局部理想气球模统计')}

def desc():
    return reference_page(desc_tables(a,b,scan),
        intro='Case1 采用 k = q = 1、η = 0.01，电子和离子的密度、温度分别相同。七个自由边界平衡均保持 n/n₀ = T/T₀ = 1 − 0.99ρ²，名义体平均比压从 0.2% 增至 1.4%。',
        heading='温度与密度随比压一同升高',
        trend='以 0.8% 平衡为基准，优先要求各点的芯部密度、温度随比压单调不减，再筛查有理面位置。由于归一化剖面形状固定，七点在任一相同的 ρ 处，密度和温度都逐点升高。',
        range_note='旋转变换图中的竖线表示每个平衡在 0.2 ≤ ρ ≤ 0.9 内的 |ι| 取值范围。各图按名义比压排列，七个点分别满足平衡条件。点与点之间的过渡过程尚未求解。',
        residual='七点的 f<sub>V</sub> 均低于 10⁻³。法向场、总压、安培残差的采样峰值分别不超过 0.335%、0.243%、0.232%。法向场峰值最高的工作点为 1.0%。Redl 四项误差在七点中的最大值为 0.269%。',
        currents='部分线圈需要换向。由 1.0% 到 1.2%，IVPFC1 的单根线圈电流从 −212.2 kA 变为 −117.9 kA。实际电源的极性、额定电流、变化速率及共用电源约束尚未核验，表中电流不能直接作为供电时序。',
        collisions='在 ρ = 0.5 处，电子的 ν<sub>∗</sub> 为 0.282–0.443，离子为 0.224–0.354，均位于优先选取的 0.03–0.5 区间。0.01–1 是中径工作点的筛选范围。七点的最大弦均密度均低于估算上限的 49%。',
        crossing='七个工作点都在 0.2 ≤ ρ ≤ 0.9 内避开 4/10、4/9、4/8 和 4/7。最接近这四条共振的是 1.0% 点，|ι| 最大值约为 0.49773，距 4/8 约 0.00227。该差值衡量旋转变换的间隔，不能据此推断磁岛宽度。',
        limits='若固定 ρ 处的 |ι| 随比压连续变化，则在上述中间区域内，从 0.2% 到 0.4% 必须经过 4/9，从 1.0% 到 1.2% 必须经过 4/8。离散点的筛查无法保证整个升压过程无岛。',
        current_note='实线为平衡的环向体电流密度，虚线为 QA–Redl 结果。轴处 I(0) = I′(0) = 0，薄壳平均体电流密度仍可有限。0.4% 至 1.4% 的六个工作点在最外层与 Redl 局部反号。以各自平衡的体电流密度峰值归一化，边缘差值最大约 3.4%，出现在 1.0% 点。LCFS 面电流密度 K 的单位为 A/m，另由面电流势计算。',
        stability=bal.reference_summary(ref_spectra))

def reference_page(tables,*,intro,heading,trend,range_note,residual,currents,collisions,
                   crossing,limits,current_note,stability,method_note='',ripple_note='',auxiliary=''):
    faces=''.join(figure(f'section-b{i*2+2:02d}',f'⟨β⟩ = {v}',f'名义比压 {v} 的磁面和原始真空场对照').replace('<figure>',f'<figure id="b{i*2+2:02d}">') for i,v in enumerate(bms))
    return (para(intro)
     +io_index(('输入',[('input','温密形状与工作点')]),
               ('计算',[('solve','自由边界与自举电流'),('residual','平衡残差')]),
               ('零维参数',[('equilibria','平衡参数'),('coils','线圈与面电流'),('scan','比压扫描'),('operating','温密与碰撞率')]),
               ('一维剖面',[('profiles','温密、压强与电流密度'),('rational','旋转变换与有理面'),
                        *([('extra-roots','辅助有理面')] if auxiliary else []),
                        ('transport','QA 与输运'),('stability','Mercier 与气球模')]),
               ('二维截面',[('sections','磁面与真空场对照')]),
               ('数值核验',([('outer','外侧磁面')] if here in (D2,D4) else [])+[('window','局部窗口与沿场分辨率')]))
     +h('input','温密剖面与比压工作点')
     +para('以 eV 为温度单位，双组分总压强为 p = 2enT。固定归一化剖面形状，在各名义比压点分别确定芯部温度和密度。')
     +para('七个工作点从 0.2% 到 1.4%，间隔 0.2 个百分点。优先要求两条剖面随比压单调不减，再检查中间区域的低阶有理面。'
           '取 0.2 ≤ ρ ≤ 0.9 为中间区域，重点筛查 |ι| = 4/10、4/9、4/8 和 4/7。')
     +h('solve','自由边界平衡与自举电流自洽')
     +para('各工作点均固定线圈位置，要求自由边界平衡与 QA–Redl 自举电流自洽。气球模仅在求解后评估。' if here==D4 else
           '各工作点独立求解。固定线圈位置，调节线圈电流、边界形状、总环向磁通、电流剖面与面电流势，使边界条件和 QA–Redl 自举电流同时满足数值要求。气球模仅在求解后评估。')
     +para(method_note or '使用官方 DESC 0.17.4。平衡取 L = M = N = 12，面电流势取 M<sub>Φ</sub> = N<sub>Φ</sub> = 12。边界目标沿用 BoundaryError 默认归一化，收敛后在 128 × 128 和 192 × 192 网格复核。')
     +para('装置参数以原版真空场为基准。各约束的归一化方式和网格见'+link(P,'DESC 数值精度')+'。')
     +h('residual','体内与边界残差')
     +para('体力残差采用 55 阶体积求积。边界三项在每场周期 192 × 192 的网格统计。均值与 RMS 按实际曲面面积加权，峰值为采样最大值。Redl 的 dρ 和 ds 两行取 161 个磁面，最后一行取 81 面、161 面两种积分权重下的最大误差，定义见'+link(P,'DESC 数值精度','#residual')+'。')
     +matrix(*tables['residual'])
     +para(residual)
     +h('equilibria','零维参数 · 七个工作点的平衡量')
     +matrix(*tables['parameters'])
     +h('coils','线圈电流与面电流势')
     +para('CFQS 的 34 根线圈按 10 组给出。每组模块化线圈（MC）和环向场线圈（TFC）各含 4 根线圈，每组极向场线圈（PFC）各含 2 根。表中为单根线圈的带符号电流，方向按线圈文件约定。G<sub>sheet</sub> 为净极向面电流，I<sub>sheet</sub> 固定为零。')
     +matrix(*tables['coils'])
     +para(currents)
     +h('scan',heading)
     +para(trend)
     +gallery(('core-n','芯部密度'),('core-t','芯部温度'),('collisionality','ρ = 0.5 处的归一化碰撞率'),('range-iota','0.2 ≤ ρ ≤ 0.9 内的 |ι| 范围'))
     +para(range_note)
     +h('operating','温密比例与归一化碰撞率')
     +para('ν<sub>∗e</sub> 与 ν<sub>∗i</sub> 使用 QA–Redl 定义，在 ρ = 0.5 直接取值，表中斜线分隔电子与离子两项。密度占比取两条中平面径向弦中较大的弦平均值，Sudo 密度上限按吸收功率 0.25 MW 估算。')
     +matrix(*tables['operating'])
     +para(collisions)
     +h('profiles','一维剖面 · 温密、总压强与体电流密度')
     +para('九幅图沿用相同的比压配色。横坐标 ρ 为归一化环向磁通的平方根。点击图片可以放大查看采样点或切换相邻图。')
     +gallery(('temperature','电子与离子温度'),('density','电子与离子密度'),('pressure','双组分总压强'),('current','环向体电流密度与 QA–Redl 对照'))
     +para(current_note)
     +h('rational','旋转变换与有理面')
     +gallery(('iota','旋转变换 ι'),kind='one')
     +para('图中虚线标示中间区域内关注的四条共振。')
     +para('图中保留 DESC 的有符号 ι，表格取 |ι|。中间区域指 0.2 ≤ ρ ≤ 0.9。每格给出全径向范围内的交点位置，破折号表示未检测到该交点。')
     +matrix(*tables['iota'])
     +para(crossing)
     +note(limits)
     +auxiliary
     +h('transport','准轴对称性与新经典输运')
     +transport_plots()
     +para('菱形标记为 ρ = 0.30、0.60、1.00 处的有效波纹度加密结果。')
     +(para(ripple_note) if ripple_note else '')
     +h('stability','局部稳定性 · Mercier 判据与气球模')
     +gallery(('mercier','Mercier 判据'),('ballooning','无穷大 n 理想气球模最大本征值'))
     +para('Mercier 纵轴为对称对数刻度。气球模图只显示 D<sub>Mercier</sub> &gt; 0 的采样面，正、负半轴分别采用线性刻度。λ<sub>max</sub> &gt; 0 表示局部不稳定。')
     +matrix(*tables['stability'])
     +para(stability)
     +para('局部稳定性统计采用'+link(P,'统一 110 面网格','#ballooning')+'。径向采样不均匀，正值面数占比不能直接衡量失稳区宽度。')
     +h('sections','二维截面 · 有限比压与原始真空场')
     +para('每幅图同时显示半个场周期处（左，φ = π/2）和零环向角处（右，φ = 0）。灰线和叉号为原始真空场，彩线和空心圆为有限比压平衡。磁面取 ρ = 0.25、0.50、0.75、1.00。')
     +'<div class="gallery surfaces">'+faces+'</div>'
     +(bal.reference_checks(site_api,ref_spectra) if here==D else
       bal.case2_checks(site_api,case2_spectra) if here==D2 else
       bal.case4_checks(site_api,case4_spectra)))

def case2():
    _,bb,_=case2_reference
    return (para('Case2 的参考剖面取 k = 2、q = 1、η = 0.01。密度与温度的归一化形状为 1 − 0.99ρ⁴，总压强的归一化形状为 (1 − 0.99ρ⁴)²。')
       +io_index(('输入',[('input','剖面形状与初值')]),
                 ('参考平衡',[('desc','DESC 自由边界平衡'),('siesta','SIESTA 与磁场拓扑')]),
                 ('后处理',[('ballooning','局部理想气球模')]),
                 ('1.4% 比压',[('methods','气球模优化'),('analyses','剖面与电流扫描')]))
       +h('input','剖面形状与初值')
       +para('沿用 Case1 的七个名义比压点。以各点对应的几何和电流为初值，代入 Case2 的温密剖面，重新求解自由边界平衡与自举电流。')
       +h('desc','参考平衡 DESC')
       +para(f'名义体平均比压从 {bms[0]} 到 {bms[-1]}。'+axis_summary(bb)+'选择比压可直接查看磁面截面。')
       +'<nav class="list-of-links" aria-label="截面位置">'+''.join(link(D2,bm,f'#b{2*i+2:02d}') for i,bm in enumerate(bms))+'</nav>'
       +directory([(D2,'查看温密与碰撞率、自由边界平衡与自举电流残差、线圈电流、有理面和九项径向剖面。')])
       +h('siesta','参考平衡 SIESTA')
       +directory([(I2,siesta2.label+' 共用同一真空室。各点采用对应的 DESC 平衡和线圈电流，分别给出力残差、剖面变化与终态磁场拓扑。')])
       +h('ballooning','局部理想气球模')
       +bal.case2_overview(site_api,case2_spectra)
       +h('methods','1.4% 比压 · 气球模优化')
       +study.comparison(site_api)
       +directory(OPTIMIZATIONS2.items())
       +h('analyses','1.4% 比压 · 剖面与电流扫描')
       +para('两条路径都从同一个参考平衡出发。分析一允许压强形状改变，分析二在每个径向位置保持压强不变。')
       +directory(ANALYSES2.items()))

CASE4_SHAPE='F(ρ) = 0.01 + 0.99(1 − ρ²)²'

def case4():
    _,bb,scans=case4_reference
    onset=next((i for i,d in enumerate(case4_spectra) if d['summary']['unstable']),None)
    onset_note=''
    if onset and scans[onset-1]['max_mid']<.5 and scans[onset]['min_mid']>4/7:
        onset_note=para(f'统一网格上首次检出正本征值的工作点为 {bms[onset]}。'
                  f'从 {bms[onset-1]} 到 {bms[onset]}，中间区域（0.2 ≤ ρ ≤ 0.9）的 |ι| 区间从 {bb[13][onset-1]} 变为 {bb[13][onset]}。'
                  '若各磁面的 |ι| 随升压连续变化，途中将穿过 4/8 和 4/7。'
                  '这两个工作点的磁场和电流分布均有变化，无法单独确定固定磁场位型的临界比压。')
    return (para('Case4 取 k = 1、q = 2、η = 0.01。温度和密度的归一化剖面为 '+CASE4_SHAPE+'，总压强满足 p(ρ)/p(0) = F(ρ)²。')
       +io_index(('输入',[('input','剖面形状与边缘条件')]),
                 ('参考平衡',[('desc','DESC 自由边界平衡'),('siesta','SIESTA 与磁场拓扑')]),
                 ('后处理',[('ballooning','局部理想气球模')]))
       +h('input','温密剖面与边缘条件')
       +para('与 '+link('Case1','Case1')+' 相比，'+link(S,'剖面指数 q','#cases')+' 从 1 变为 2。两组的温度和密度在 LCFS 均保留各自轴值的 1%，压强保留轴值的 0.01%。'
             'Case4 的 F′(ρ) = −3.96ρ(1 − ρ²)，磁轴和 LCFS 处的温度、密度与压强梯度均为零。边缘压强仍有限。')
       +h('desc','参考平衡 DESC')
       +para(f'名义体平均比压从 {bms[0]} 到 {bms[-1]}。'+axis_summary(bb)+'选择比压可直接查看磁面截面。')
       +'<nav class="list-of-links" aria-label="截面位置">'+''.join(link(D4,bm,f'#b{2*i+2:02d}') for i,bm in enumerate(bms))+'</nav>'
       +directory([(D4,'查看自由边界与 QA–Redl 自洽残差、线圈与面电流、温密与碰撞率、有理面位置、九项径向剖面及磁面截面。')])
       +h('siesta','参考平衡 SIESTA')
       +directory([(I4,'从各点的 DESC 平衡和线圈电流出发，比较力残差、剖面与终态磁场。查看步长加密与两种径向插值下的周期点。')])
       +para('七个工作点均在达到力平衡容差前用完迭代步数。'+link(I4,'终态周期点','#periods')+' 反映各自的末步磁场。'
             '本次 WOUT 接口没有把 DESC 面电流势作为独立电流源传入。')
       +h('ballooning','局部理想气球模')
       +onset_note
       +bal.case4_overview(site_api,case4_spectra))

def axis_summary(bb):
    def change(name,values,unit):
        vals=list(map(float,values))
        diffs=[y-x for x,y in zip(vals,vals[1:])]
        if min(diffs)>0:
            return f'{name}由 {vals[0]:.3f} {unit} 逐点升至 {vals[-1]:.3f} {unit}。'
        trend='单调不减' if min(diffs)>=0 else '在部分相邻工作点之间下降'
        return f'{name}{trend}，范围为 ({min(vals):.3f}–{max(vals):.3f}) {unit}。'
    return '按名义比压从低到高排列，'+change('芯部密度',bb[17],'× 10¹⁹ m⁻³')+change('芯部温度',bb[18],'keV')

def resonance_summary(scans):
    nearest=[]
    at_risk=[]
    for beta,v in zip(bms,scans):
        for den in (10,9,8,7):
            level=4/den
            lo,hi=v['min_mid'],v['max_mid']
            if lo<=level<=hi or any(.2<=r<=.9 for r in v['roots'][f'4/{den}']):
                at_risk.append(f'{beta} 点的 4/{den}')
            else:
                nearest.append((min(abs(lo-level),abs(hi-level)),beta,den))
    if at_risk:
        return '在 0.2 ≤ ρ ≤ 0.9 内，检测到的目标共振包括'+'、'.join(at_risk)+'。'
    gap,beta,den=min(nearest)
    return (f'七个工作点在 0.2 ≤ ρ ≤ 0.9 内均避开 4/10、4/9、4/8 和 4/7。'
            f'与这四条共振的最小 |ι| 间隔约为 {gap:.4g}，出现在 {beta} 点，最接近 4/{den}。')

def transition_note(scans,*,grouped=False):
    intervals=[]
    for b0,b1,x,y in zip(bms,bms[1:],scans,scans[1:]):
        levels=[]
        for den in (10,9,8,7):
            if x['max_mid']<4/den<y['min_mid'] or y['max_mid']<4/den<x['min_mid']:
                levels.append(f'4/{den}')
        if grouped and levels:
            if x['min_mid']>y['max_mid']:
                levels.reverse()
            intervals.append(f'从 {b0} 到 {b1} 会经过 '+'、'.join(levels))
        else:
            intervals.extend(f'从 {b0} 到 {b1} 会经过 {level}' for level in levels)
    region='中间区域内各' if grouped else ''
    lead='若'+region+'固定 ρ 处的 |ι| 在升压时连续变化，'+'，'.join(intervals)+'。' if intervals else ''
    return lead+'四条目标共振之外仍有其他有理面。交点位置无法给出磁岛宽度，也无法保证连续升压过程中无岛。'

def extra_roots_table(scans):
    names={'2/6':'2/6 = 1/3','6/14':'6/14 = 3/7','4/6':'4/6 = 2/3',
           '3/5':'6/10 = 3/5','3/4':'6/8 = 3/4','5/6':'10/12 = 5/6'}
    def positions(roots):
        return '<br>'.join(f'<strong>{r:.5f}*</strong>' if .2<=r<=.9 else f'{r:.5f}' for r in roots) or '—'
    levels=[(group,k) for group,keys in AUXILIARY_RESONANCES.items() for k in keys]
    rows=[[names.get(k,k),*[positions(v[group+'_roots'][k]) for v in scans]] for group,k in levels]
    active=[]
    for label,v in zip(bms,scans):
        inside=[k for group,k in levels if k in v[group+'_mid_crossings']]
        if inside:
            active.append(label+'（'+'、'.join(inside)+'）')
    finding=('中间区域内有辅助有理面交点的工作点为 '+'，'.join(active)+'。' if active else
             f'七个工作点的中间区域内均未检出这 {len(rows)} 条辅助有理面的交点。')
    error=max(v[group+'_root_error'] for v in scans for group in AUXILIARY_RESONANCES)
    check=(f'在交点处用 DESC 回代，最大 |Δι| 为 {error:.3g}。'
           if any(v[group+'_roots'][k] for v in scans for group,k in levels) else '')
    return (h('extra-roots','辅助有理面的交点')
            +para(f'主筛选条件仍为上表的四条共振。下表另查 {len(rows)} 条有理面，仅作风险提示。CFQS 有两个场周期，同一 |ι| 的等价分数合并为一行。')
            +para('在 401 个等距 ρ 上计算 |ι|，取 M = N = 64，以三次样条插值求交点。'+check+
                  '各列给出 ρ，星号标出 0.2 ≤ ρ ≤ 0.9 内的交点，破折号表示全径向范围内未检出交点。')
            +grid(['|ι|',*bms],rows,'辅助有理面的交点位置',True)
            +para(finding+'有理面的位置只说明可能发生共振，磁岛的存在与宽度还需检查磁场拓扑。'))

def desc2():
    return scan_page(case2_reference,case2_spectra,
        intro='Case2 采用 k = 2、q = 1、η = 0.01。电子与离子的温度相同，密度相同。七个自由边界平衡均保持 n/n₀ = T/T₀ = 1 − 0.99ρ⁴，p/p₀ = (1 − 0.99ρ⁴)²。',
        method_note='以同一名义比压的 Case1 几何与电流为初值，按 Case2 剖面重新求解。采用官方 DESC 0.17.4，平衡 L = M = N = 12，面电流势 M<sub>Φ</sub> = N<sub>Φ</sub> = 12。保留 BoundaryError 的默认归一化，0.8%、1.2% 和 1.4% 点在精修时提高了局部角区的残差权重。七点统一用 128 × 128 和 192 × 192 两套边界网格复核。',
        trend='归一化剖面形状固定，因此任意固定 ρ 处的密度、温度和压强均随比压逐点升高。两条中平面径向弦的平均密度也逐点升高。')

def desc4():
    summary=bal.case4_sign(bms,case4_spectra,joint=False)
    return scan_page(case4_reference,case4_spectra,
        intro='Case4 采用 k = 1、q = 2、η = 0.01。电子与离子的密度相同，温度相同。七个平衡保持 n/n₀ = T/T₀ = '+CASE4_SHAPE+'，p/p₀ = F(ρ)²。边缘压强为轴值的 10⁻⁴，边缘压强对 ρ 的导数为零。',
        method_note=('先用官方 DESC 0.17.4 求解三维自由边界平衡，联合调整边界形状、线圈电流、面电流势、等离子体电流剖面、温度和密度的幅值以及总环向磁通。'
                     '平衡取 L = M = N = 12，面电流势取 M<sub>Φ</sub> = N<sub>Φ</sub> = 12。'
                     '随后在部分工作点保持等离子体内部平衡不变，进一步调整面电流势的周期部分和各组独立线圈电流。'
                     '边界目标始终采用 BoundaryError 默认归一化，部分精修阶段提高了局部角区的残差权重。最后用 128 × 128 和 192 × 192 两套边界网格复核。'),
        trend='各点温密形状固定。同一 ρ 处的密度、温度和压强以及两条中平面径向弦的平均密度均随比压单调不减。',
        stability=(summary+'主图以 10⁻³ 为单位，插图放大 0.6% 点的局部曲线。'
                   +link(D4,'外侧加密图','#outer')+'以 10⁻⁶ 为单位。两图在零线上下分别使用线性刻度，跨图比较时请按刻度读数。'),
        auxiliary=extra_roots_table(case4_reference[2]))

def scan_page(series,spectra,*,intro,trend,method_note='',stability='',auxiliary=''):
    aa,bb,scans=series
    tables=desc_tables(aa,bb,scans)
    peaks='、'.join(f'{max(map(float,aa[j])):.4f}%' for j in (11,14,17))
    redl=max(v['redl_81_and_161_max_pct'] for v in scans)
    def span(key):
        values=[v[key] for v in scans]
        return f'{min(values):.4f}–{max(values):.4f}'
    return reference_page(tables,
        intro=intro,method_note=method_note,
        heading='温度、密度与名义比压',
        trend=axis_summary(bb)+trend,
        range_note='旋转变换图中的竖线表示各点在 0.2 ≤ ρ ≤ 0.9 内的 |ι| 取值范围。连线仅用于比较离散工作点。',
        residual=(f'七点的体力残差 f<sub>V</sub> 最大为 {max(map(float,aa[7])):.4f} × 10⁻³。'
                  f'法向场、总压和安培残差的最高采样峰值分别为 {peaks}。Redl 四项误差的最大值为 {redl:.4f}%。'),
        currents='各列对应独立的平衡解。实际电源的极性、额定电流、变化速率及共用电源约束需另行核验。',
        collisions=(f'在 ρ = 0.5 处，电子的 ν<sub>∗</sub> 为 {span("nu_e05")}，离子为 {span("nu_i05")}。'
                    f'弦均密度与 Sudo 估算上限之比在七点中最高为 {max(map(float,bb[21])):.3f}%。'),
        crossing=resonance_summary(scans),
        limits=transition_note(scans,grouped=bool(auxiliary)),
        auxiliary=auxiliary,
        ripple_note=f'七个平衡共复核 21 个加密采样点。与常规网格相比，ε<sub>eff</sub> 的最大相对变化为 {max(v["ripple_refinement_pct"] for v in scans):.3f}%。',
        current_note='平衡与 QA–Redl 的环向体电流密度采用相同的薄壳平均。轴处 I(0) = I′(0) = 0，体电流密度仍可有限。LCFS 处的面电流密度 K 由面电流势另行计算。',
        stability=stability or bal.reference_summary(spectra))

def optimization():
    data=results[here]
    checks=data['checks']
    second=here in METHODS2
    ref_a,ref_b,ref_scan=case2_reference if second else (a,b,scan)
    fixed=here in (O1,O21)
    ref_path,pathway=(D2,TRANSITION2) if second else (D,TRANSITION)
    qa0,qa1=checks['QA_edge']
    delta=(qa1/qa0-1)*100
    change='上升' if delta>0 else '下降'
    crossing_text='，'.join(f"{key} 的交点在 ρ = "+'、'.join(f'{x:.5f}' for x in roots)
                           for key,roots in checks['mid_crossings'].items())
    label='方法一' if fixed else '方法二'
    def pair(reference,values):
        return [[original[-1],value] for original,value in zip(reference,values)]
    tables=desc_tables(pair(ref_a,data['a']),pair(ref_b,data['b']),[ref_scan[-1],data['scan']])
    def compare(key):
        return matrix(*tables[key],columns=['指标','参考平衡',label])
    ne,te=float(data['eta_n']),float(data['eta_T'])
    edges=grid(['边缘与磁轴之比','参考平衡',label],[
        ['n(1) / n(0)','0.01000000',f'{ne:.8f}'],
        ['T(1) / T(0)','0.01000000',f'{te:.8f}'],
        ['p(1) / p(0)','0.00010000',f'{ne*te:.8f}']],'温度、密度与压强的边缘约束',True)
    thermal=('固定参考平衡的密度与温度剖面，包括轴值。总压强剖面 p = 2enT 也保持不变。'
             if fixed else
             '密度与温度分别用最高 10 阶的 ρ 偶次多项式表示，独立调整系数。两条剖面都要求单调不增、磁轴处一阶导数为零，且各自满足'+link(S,'边缘约束','#eta')+'。')
    return (para('从 '+ref_path.split('/')[0]+' 名义 ⟨β⟩ = 1.4% 的'+link(ref_path,'DESC 参考平衡','#stability')+'出发。'+(METHODS2 if second else METHODS)[here])
        +io_index(('输入',[('method','初态与优化变量')]),
                  ('计算',[('objectives','目标与采样'),('residual','平衡残差')]),
                  ('零维参数',[('balance','平衡参数'),('coils','线圈与面电流'),('operating','温密与碰撞率')]),
                  ('一维剖面',[('profiles','温密、压强与电流密度'),('rational','旋转变换与有理面'),('transport','QA 与输运'),('stability','Mercier 与气球模')]),
                  ('二维截面',[('geometry','磁面与 Boozer 场强')]),
                  ('数值核验',[('window','外侧磁面' if second else '局部窗口'),('along','沿场加密')]))
        +h('method','初态与优化变量')
        +para('起点采用原参考平衡的 LCFS、线圈电流和温密剖面。固定线圈位置与形状。')
        +items('调整各组线圈电流、末闭合磁面（LCFS）形状、等离子体电流剖面、总环向磁通 Ψ 和面电流势。平衡取 L = M = N = 12，面电流势的周期部分取 M<sub>Φ</sub> = N<sub>Φ</sub> = 12。净环向面电流 I<sub>sheet</sub> 固定为零。',
               thermal+'电子和离子的密度相同，温度相同。')
        +h('objectives','优化目标与气球模采样')
        +items('<strong>装置参数与比压。</strong>维持真空场的大半径 R₀、环径比 A 和边界 G<sub>LCFS</sub>（rbtor），目标体平均比压为 1.4%。',
               '<strong>自由边界与自举电流。</strong>用 DESC 的 <code>ForceBalance</code> 约束体内力平衡，按 <code>BoundaryError</code> 默认归一化处理法向磁场、总压和面电流的安培定律残差。要求自举电流满足 QA–Redl 自洽条件。',
               '<strong>旋转变换与气球模。</strong>全域要求 |ι| &lt; 1，且在 0.2 ≤ ρ ≤ 0.9 内保持 4/8 &lt; |ι| &lt; 4/7。针对参考平衡失稳区内的代表磁面优化局部理想气球模，目标为 λ<sub>max</sub> ≤ 0。',
               '<strong>次要目标。</strong>尽量扩大 Mercier 判据为正的区间并降低准轴对称（QA）误差。有效波纹度只在后处理中计算。')
        +(study.sampling(site_api,fixed) if second else para('原优化根据 41 面网格选点。当时检出的 10 个失稳面均在 α = 0、ζ₀ = 0 处取到最大本征值。优化时在这组参数下，选取 ρ = 0.500、0.550、0.625、0.675 和 0.725 计算梯度。每次试步在 0.475 至 0.775 的 13 个磁面检查，沿磁力线从 −12π 到 12π 取 4 800 点。'))
        +h('residual','自由边界与自举电流残差')
        +para('验收时按'+link(P,'四项平衡残差','#residual')+'的定义计算。体力取 55 阶求积结果，三项边界残差取每场周期 192 × 192 网格的面积均值、均方根和采样峰值。')
        +compare('residual')
        +para('QA–Redl 残差衡量磁面平均 ⟨<b>J</b>·<b>B</b>⟩ 的相对 L₂ 偏差。dρ、ds 两行取 161 面结果，最大值涵盖 81 面和 161 面两档网格及两种积分权重。')
        +h('balance','零维参数 · 参考平衡与优化终态')
        +compare('parameters')
        +h('coils','线圈与面电流')
        +compare('coils')
        +para('表中电流按线圈文件约定给出单根线圈的带符号值。G<sub>sheet</sub> 表示净极向面电流。线圈电源的额定值和共用电源限制仍需单独核实。')
        +h('operating','温密、碰撞率与边缘条件')
        +compare('operating')
        +para('ρ = 0.5 处的碰撞率分别列出电子与离子数值。最大弦均密度取两条中平面径向弦的较大值，Sudo 密度上限按吸收功率 0.25 MW 估算。')
        +edges
        +para('η<sub>n</sub> 和 η<sub>T</sub> 分别用各自的轴值归一化。压强的边轴比为 η<sub>n</sub>η<sub>T</sub>。'
              +('方法一的温度、密度和压强曲线均与参考平衡重合。' if fixed else '方法二从原始参考剖面直接出发，新增高阶系数初值均为零。允许改变轴值和内部形状，用在两端取零的基函数调整形状，保持两个边轴比。'))
        +h('profiles','一维剖面 · 温密、总压强与体电流密度')
        +gallery(('density','电子与离子密度'),('temperature','电子与离子温度'),('pressure','双组分总压强'),('current','环向体电流密度与 QA–Redl 对照'))
        +h('rational','旋转变换与有理面')
        +gallery(('iota','旋转变换 ι'),kind='one')
        +compare('iota')
        +para('中间区域取 0.2 ≤ ρ ≤ 0.9。表中给出全径向范围内的交点 ρ，破折号表示未检测到交点。旋转变换图保留 ι 的符号。有理面的位置不足以确定磁岛宽度。')
        +para('优化后，4/10、4/9、4/8、4/7 在中间区域均无交点。其他有理面仍可能穿过该区域，其中'+crossing_text+'。')
        +para('在'+link((ISLANDS2 if second else ISLANDS)[here]+'/topology',label+'的磁岛分析','#islands')+'中查看 SIESTA 终态的周期轨道及其步长和插值复核。')
        +h('transport','准轴对称性与新经典输运')
        +transport_plots()
        +para(f'LCFS 上的 QA 误差由 {qa0:.5f} 变为 {qa1:.5f}，相对{change} {abs(delta):.2f}%。这个变化仅描述最外磁面。')
        +para(f"有效波纹度的菱形点为 ρ = 0.30、0.60、1.00 处的加密结果。优化平衡在三处加密前后的最大相对变化为 {data['scan']['ripple_refinement_pct']:.3f}%。")
        +h('stability','局部理想气球模与 Mercier 判据')
        +para('按'+link(P,'统一的径向和场线网格','#ballooning')+'复核。气球模在 110 个径向位置采样，各平衡分别只统计 D<sub>Mercier</sub> &gt; 0 的有效面。λ<sub>max</sub> &gt; 0 表示该面局部失稳。')
        +compare('stability')
        +bal.common_note(site_api,checks)
        +para('上表在各平衡的全部有效面中取最大值。参考平衡的正值采样范围为 ρ = ' +
              bal.spans(ref_scan[-1]['rho_unstable']) + '。' +
              (label+'在有效采样面上均未检出正值。' if not data['scan']['unstable']
               else label+'的正值采样范围为 ρ = '+bal.spans(data['scan']['rho_unstable'])+'。'))
        +gallery(('ballooning','局部理想气球模最大本征值'),('mercier','Mercier 判据'))
        +para('气球模图在零线上下分别使用线性刻度，圆点为采样位置。Mercier 图使用对称对数刻度。')
        +('' if fixed else para('本图的参考平衡和方法二终态分别对应'+link(pathway,'分析一','#sign')+
                              '的 ξ = 0 和 ξ = 1。各平衡与其对应端点在 110 个径向位置的本征值和 Mercier 筛选结果均一致。各图纵轴范围随所画曲线调整。'))
        +h('geometry','二维截面 · 磁面与 Boozer 场强')
        +gallery(('section','参考平衡与'+label+'的磁面截面'),('boozer',label+'的 LCFS 场强 |B|'))
        +(study.section_change(site_api,checks) if second else '')
        +para('LCFS 场强图取一个场周期，红色表示强场，蓝色表示弱场。强场侧位于 θ<sub>B</sub> = π 附近，局部极大值可分布于其两侧。')
        +(study.refinements(site_api,data,label) if second else original_refinements(data,label,fixed)))

def original_refinements(data,label,fixed):
    detail=data['checks']['line_refinement']
    return (bal.focus_table(site_api,[ref_spectra[-1],data['spectrum']],['参考平衡',label],section='window')
        +(bal.window_table(site_api,data['spectrum'],label) if fixed else '')
        +bal.data_link(site_api)
        +h('along','沿场加密与离散误差')
        +para(f"原优化另有一组沿场抽查。保持场线长度不变，将沿线采样加密至 24 001 点。在 18 个径向位置抽查 {len(detail['alpha_index'])} 个场线标签和 33 个偏移角，覆盖原失稳区的相邻磁面中点。抽查本征值均为负。")
        +grid(['ρ','16 001 点（10⁻⁶）','24 001 点（10⁻⁶）'],
              [[f'{r:.3f}',f'{x*1e6:.3f}'.replace('-','−'),f'{y*1e6:.3f}'.replace('-','−')] for r,x,y in
              zip(detail['rho_check'],detail['initial'],detail['refined'])],
              '沿场线加密前后的最大本征值（10⁻⁶）',True)
        +para('16 001 点一列取全部 32 个场线标签的最大值。加密抽查保留了这四个磁面在原网格上各自取得最大本征值的场线标签。局部判稳限于离散网格，不能据此判断全局理想模及非线性演化。'))

LOGO="""<svg viewBox="0 0 90 90" fill="none" aria-hidden="true">
<g transform="translate(45 45) rotate(-21)" stroke-width="1.7">
<ellipse rx="42" ry="24" stroke="#eaf7fd"/>
<ellipse rx="18" ry="8" stroke="#eaf7fd"/>
<g stroke="#7bc4e9"><ellipse cx="30" rx="12" ry="14"/><ellipse cx="-30" rx="12" ry="14"/>
<ellipse cx="0" cy="16" rx="16" ry="8"/><ellipse cx="0" cy="-16" rx="16" ry="8"/>
<ellipse cx="21" cy="11" rx="14" ry="9.5" transform="rotate(-28 21 11)"/>
<ellipse cx="-21" cy="-11" rx="14" ry="9.5" transform="rotate(-28 -21 -11)"/>
<ellipse cx="-21" cy="11" rx="14" ry="9.5" transform="rotate(28 -21 11)"/>
<ellipse cx="21" cy="-11" rx="14" ry="9.5" transform="rotate(28 21 -11)"/></g></g></svg>"""
INDEX=[]
def text(fragment):
    return ' '.join(unescape(re.sub('<[^>]*>',' ',fragment)).split())
def render(path,title,body,extra='',reserve=False):
    global prefix,here
    here=path
    prefix='../'*len(path.split('/')) if path else ''
    search=path=='Source-Code'
    html=body()
    if path==ISLANDS[O2]:
        html=(html+'<nav class="list-of-links transition-entry" aria-label="相关分析">'
              +'<strong>相关分析</strong>'+''.join(link(k) for k in ANALYSES)+'</nav>')
    if not search and not reserve and path not in ('',PREP,'Case1','Case2','Case4'):
        search_title=path.split('/')[0]+' · '+title if path.startswith(('Case2/','Case4/')) else title
        if path in ANALYSES:search_title='Case1 · '+title
        for start,group in enumerate(re.split(r'<h2 id="',html)):
            if not start:
                anchor='';label=search_title
            else:
                anc,group=group.split('">',1)
                section,group=group.split('</h2>',1)
                anchor='#'+anc;label=search_title+' / '+text(section)
            # Include row and column labels, not the numerical cells.
            flat=text(re.sub(r'<(?:table|nav|math)\b.*?</(?:table|nav|math)>','',group,flags=re.S))
            headers = dict.fromkeys(text(t) for t in re.findall(r'<th\b[^>]*>(.*?)</th>',group,flags=re.S))
            headers = [v for v in headers if not v.endswith('%')]
            INDEX.append([path+'/index.html'+anchor,label,flat.replace('原图 ↗','')+' '+' '.join(headers)])
    if not path:crumb='首页'
    else:
        crumb=f'<a href="{prefix}index.html">首页</a><span class="sep">/</span>'
        if '/' in path:
            crumb+=link(path.split('/')[0])+'<span class="sep">/</span>'
        last=title
        for parent in SIESTA_ROOTS:
            if path.startswith(parent+'/'):
                crumb+=link(parent)+'<span class="sep">/</span>'
                if parent in ISLAND_ROOTS:last=title.split(' · ')[-1]
                break
        crumb+=f'<span>{last}</span>'
    after=('<footer><a href="#top">返回页首 ↑</a>'+extra+'</footer>') if not reserve else ''
    script='<script defer src="search-index.js"></script>' if search else ''
    target=path+('/search.html' if search else '/index.html') if path else 'index.html'
    root=prefix+'Source-Code/'
    put(target,f"""<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} · CFQS</title>
<link rel="stylesheet" href="{root}book.css"><link rel="stylesheet" href="{root}manual.css"><link rel="stylesheet" href="{root}site.css">
{script}<script defer src="{root}site.js"></script>
</head><body id="top"><a class="book-skip" href="#content">跳至正文</a>
<aside class="book-rail"><div class="book-head"><a class="book-brand" href="{prefix}index.html">{LOGO}<span>CFQS<small>低比压平衡与稳定性</small></span></a>
<form class="book-find" role="search" action="{root}search.html"><input type="search" name="q" aria-label="搜索全站" placeholder="搜索全站" required></form></div>
<nav aria-label="全站目录" class="book-toc">{nav()}</nav></aside>
<div class="book-pane">
<nav class="book-crumb" aria-label="当前位置">{crumb}<a class="repo" href="{REPO}">GitHub ↗</a></nav>
<main class="book-document chapter" id="content">
<h1>{title}</h1>
{html}
{after}
</main></div>
<dialog id="viewer" aria-labelledby="view-title"><div class="bar"><strong id="view-title"></strong><button id="back" aria-label="上一张">←</button><button id="forward" aria-label="下一张">→</button><a id="original" rel="noopener" target="_blank">原图 ↗</a><button id="close">关闭</button></div><div class="canvas"><img id="full-figure" alt=""></div></dialog>
</body></html>""")
def empty():return '<p class="small">暂无内容。</p>'
def analysis_legacy_links(path):
    """Keep nested bookmarks, URL fragments, and direct asset requests working."""
    legacy=ISLANDS[O2]+'/'+Path(path).name
    dest='../../'+Path(path).name+'/index.html'
    put(legacy+'/index.html',f"""<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="robots" content="noindex">
<title>{TITLES[path]} · CFQS</title>
<link rel="canonical" href="{BASE}{quote(path)}/">
<noscript><meta http-equiv="refresh" content="0;url={esc(dest)}"></noscript>
</head><body>
<p>本页已移至 Case1 目录。<a id="destination" href="{esc(dest)}">打开{TITLES[path]}</a></p>
<script>
const destination = document.getElementById('destination');
destination.href += location.search + location.hash;
location.replace(destination.href);
</script>
</body></html>""")
    # Only mirror existing legacy URLs. New assets live solely at the canonical path.
    for old in (ROOT/legacy).rglob('*'):
        if old.suffix not in ('.json','.png') or not old.is_file():continue
        current=ROOT/path/old.relative_to(ROOT/legacy)
        data=current.read_bytes()
        if old.read_bytes()!=data:old.write_bytes(data)
def find():
    return '<form class="find-head" role="search"><input id="q" type="search" name="q" aria-label="检索词" placeholder="检索词"><button>搜索</button></form><p id="book-count" role="status"></p><ul id="book-matches"></ul>'
render('','CFQS 低比压平衡与稳定性',home)
render(PREP,PREP,prep)
for key,fn,nxt in [(S,shape,P),(P,precision,B),(B,calibration,V),(V,vacuum,D),(D,desc,None)]:
    prefix='../../'
    render(key,TITLES[key],fn,link(nxt,'下一节 · '+TITLES[nxt]+' →') if nxt else link(P,'查看计算精度'))
render('Case1','Case1',case1)
render_siesta(sys.modules[__name__],siesta1)
for path,analysis in [(TRANSITION,render_transition),(BOOTSTRAP,render_bootstrap)]:
    prefix='../'*len(path.split('/'))
    other=BOOTSTRAP if path==TRANSITION else CURRENT_ISLANDS
    render(path,TITLES[path],lambda:analysis(site_api),link(other,'下一节 · '+TITLES[other]+' →'))
    analysis_legacy_links(path)
render_current_islands(site_api)
for path,section in ISLANDS.items():
    prefix='../../'
    render(path,TITLES[path],optimization,link(section,'下一节 · '+TITLES[section]+' →'))
render('Case2','Case2',case2)
prefix='../../'
render(D2,TITLES[D2],desc2,link(P,'查看计算精度')+'　'+link(I2,'下一节 · 参考平衡 SIESTA →'))
render_siesta(sys.modules[__name__],siesta2)
for path,section in ISLANDS2.items():
    prefix='../../'
    render(path,TITLES[path],optimization,link(section,'下一节 · '+TITLES[section]+' →'))
render(TRANSITION2,TITLES[TRANSITION2],lambda:study.transition(site_api),link(BOOTSTRAP2,'下一节 · '+TITLES[BOOTSTRAP2]+' →'))
render(BOOTSTRAP2,TITLES[BOOTSTRAP2],lambda:study.bootstrap(site_api),link('Case2','返回 Case2'))
render('Case4','Case4',case4)
prefix='../../'
render(D4,TITLES[D4],desc4,link(P,'查看计算精度')+'　'+link(I4,'下一节 · 参考平衡 SIESTA →'))
render_siesta(sys.modules[__name__],siesta4)
for j in (3,5,6):render(f'Case{j}',f'Case{j}',empty,reserve=True)
put('Source-Code/search-index.js','window.CFQS_INDEX = '+json.dumps(INDEX,ensure_ascii=False,indent=1)+';')
render('Source-Code','全站搜索',find)
def url(key):return BASE+quote(key)+'/'

def siesta_links(series):
    return '、'.join(f'[{beta}]({url(series.root+"/"+key)})' for key,beta in series.points.items())
study_rows='\n'.join(f'| [Case2 · {TITLES[k]}]({url(k)}) | {v} |' for k,v in (OPTIMIZATIONS2 | ANALYSES2).items())
put('README.md',f"""# CFQS 低比压平衡与稳定性研究

[进入 CFQS 研究网站]({BASE})

| 栏目 | 内容 |
| --- | --- |
| [剖面形状控制公式]({url(S)}) | 温度、密度与总压强的关系，六组剖面参数 |
| [DESC 数值精度]({url(P)}) | 平衡、面电流、四项残差和后处理的统一设置 |
| [自由边界指标校准]({url(B)}) | 同一 LCFS 上 CFQS 与 NCSX 的 VMEC、DESC 对照 |
| [CFQS 真空场优化]({url(V)}) | 有效波纹度、QA 误差、磁井和 Boozer 场强的变化，以及[原版真空场庞加莱图]({url(V)}#poincare) |
| [Case1 · 参考平衡 DESC]({url(D)}) | 七个工作点的温密变化、有理面筛查、平衡参数、磁面与径向剖面 |
| [Case1 · 参考平衡 SIESTA]({url(I)}) | {siesta_links(siesta1)} 自由边界计算，真空室、力平衡、压强与电流剖面、终态磁场拓扑及追踪验证 |
| [Case1 · {TITLES[O1]}]({url(O1)}) | 1.4% 比压下固定温密剖面的自由边界气球模优化 |
| [Case1 · {TITLES[ISLANDS[O1]]}]({url(ISLANDS[O1])}) | 方法一的 SIESTA 自由边界终态、力残差、剖面和磁岛诊断 |
| [Case1 · {TITLES[O2]}]({url(O2)}) | 1.4% 比压下同时调整温度与密度，两条剖面的边轴比各固定为 0.01 |
| [Case1 · {TITLES[ISLANDS[O2]]}]({url(ISLANDS[O2])}) | 方法二的 SIESTA 自由边界终态、力残差、剖面和磁岛诊断 |
| [Case1 · {TITLES[TRANSITION]}]({url(TRANSITION)}) | {ANALYSES[TRANSITION]} |
| [Case1 · {TITLES[BOOTSTRAP]}]({url(BOOTSTRAP)}) | {ANALYSES[BOOTSTRAP]} |
| [Case1 · {TITLES[CURRENT_ISLANDS]}]({url(CURRENT_ISLANDS)}) | {ANALYSES[CURRENT_ISLANDS]} |
| [Case2 · 参考平衡 DESC]({url(D2)}) | k = 2、q = 1、η = 0.01，七个参考平衡的参数、磁面、径向剖面与局部稳定性 |
| [Case2 · 参考平衡 SIESTA]({url(I2)}) | {siesta_links(siesta2)} 自由边界计算，真空室、力平衡、压强与电流剖面、终态磁场拓扑及追踪验证 |
{study_rows}
| [Case4 · 参考平衡 DESC]({url(D4)}) | k = 1、q = 2、η = 0.01，七个比压点的平衡参数、磁面、径向剖面与局部稳定性 |
| [Case4 · 参考平衡 SIESTA]({url(I4)}) | {siesta_links(siesta4)} 自由边界计算、力残差、剖面变化、终态磁场拓扑及数值验证 |

Case1 的名义体平均比压从 0.2% 增至 1.4%，芯部密度和温度均逐点升高。七个 DESC 参考平衡在 0.2 ≤ ρ ≤ 0.9 内均避开 |ι| = 4/10、4/9、4/8 和 4/7。各点独立求解，尚未验证连续升压中的磁岛演化。

两种优化均从同一 1.4% DESC 参考平衡出发。Case1 七个参考平衡及两种优化终态均按 [110 面统一网格]({url(P)}#ballooning) 复核局部理想气球模，只统计 Mercier 判据为正的磁面。{case1_outcome()}

两组优化结果的磁岛分析各自使用对应的平衡与线圈电流。分析二在固定压强的温密扫描中按净环向电流幅值排列，六个工作点独立计算，参考点沿用 [Case1 的 1.4% 结果]({url(I+'/b14')})。终态周期轨道反映给定数值磁场的结构，解读时需同时查看力平衡残差和磁力线积分复核。

Case2 参考平衡的归一化温度和密度均为 1 − 0.99ρ⁴。{axis_summary(case2_reference[1])}参考平衡不以气球模为优化目标。七个平衡采用与 Case1 相同的 [110 面统一网格]({url(P)}#ballooning)，另在 [外侧磁面]({url(D2)}#outer) 复核峰值与位置。{bal.case2_sign(case2_spectra)}

Case2 的两种优化终态在两组网格上都未检出局部理想气球模失稳。[剖面过渡]({url(TRANSITION2)}#resolution) 在 ξ = 0.9 时出现宽度很小的外侧失稳区，只有补充径向采样才检出正本征值。[等压扫描]({url(BOOTSTRAP2)}#sign) 的五档电流均保留局部失稳。两项分析均以 1.4% 参考平衡为起点。

Case2 七个参考平衡和两种优化终态沿用 Case1 七组参考平衡和两组优化平衡的 SIESTA-lyh 可执行文件。该构建以 `3daf2e5` 为基础，调整了外扩网格的斜率权重和 PCHELMS 内部线性求解容差。各点的“数据与输入”提供数值补丁与校验值。Case2 九组计算均在达到力平衡容差前用完了迭代步数。两栏磁岛分析对照 1.4% 参考平衡和两个优化终态，并分别核验初始化、电阻段和纯理想段的 1/2 周期点。

Case4 的温度和密度采用 {CASE4_SHAPE}，压强的归一化剖面为 F(ρ)²。{axis_summary(case4_reference[1])}七个参考平衡采用 [110 面统一网格]({url(P)}#ballooning) 和 [外侧 41 面网格]({url(D4)}#outer)，去重后共 140 面。{bal.case4_sign(bms,case4_spectra)}

Case4 七个工作点沿用 Case2 的 SIESTA-lyh 源码基线与真空室。0.6% 单独将外扩网格斜率权重从 0.25 调至 0.17，避免贴壁网格折叠。WOUT 提供体电流谱，DESC 的面电流势未作为独立源传入。各点均达到迭代步数上限，未满足力平衡容差。查看[力残差与剖面变化]({url(I4)}#comparison)、[追踪完整性]({url(I4)}#retention)和[中径周期点]({url(I4)}#periods)。

[数据准备](数据准备/)、[Case1](Case1/)、[Case2](Case2/)、[Case3](Case3/)、[Case4](Case4/)、[Case5](Case5/) 和 [Case6](Case6/) 对应网站的七个一级目录。Case3、Case5 和 Case6 预留。SIESTA 按参考工作点、优化方案和自举电流扫描点分别存放图表、数值诊断与运行参数。求解器和原始平衡文件另行保存。

[Source-Code](Source-Code/) 保存静态站点生成器、样式、搜索脚本和字体许可。GitHub Pages 从 main 分支根目录发布。在本目录用 Python 3.9 或更高版本执行 `python3 Source-Code/build.py` 重建页面，执行 `python3 -m http.server 8000` 后访问 [本地首页](http://localhost:8000/)。
""")
print('Built',len(list(ROOT.rglob('*.html'))),'pages and',len(INDEX),'search entries')
