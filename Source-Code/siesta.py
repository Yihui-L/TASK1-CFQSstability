"""Case1 free-boundary diagnostics. Data and figures live under the beta key."""
import csv
from html import escape

CASES = {'b02': '0.2%'}
PAGES = [('', '概览'), ('balance', '力平衡'), ('profiles', '压强与电流'),
         ('topology', '磁场拓扑'), ('checks', '数值验证'), ('files', '数据与输入')]


def render_siesta(g):
    root = g.I
    h, p, table = g.h, g.para, g.grid

    def index():
        rows = []
        for i, beta in enumerate(g.bms, 1):
            key = f'b{2*i:02d}'
            if key in CASES:
                assert CASES[key] == beta
                links = '<nav class="case-pages" aria-label="'+beta+'">' + ''.join(
                    g.link(root+'/'+key+('/'+s if s else ''), t) for s,t in PAGES) + '</nav>'
            else:
                links = '尚未计算'
            rows.append([beta+' · '+key, links])
        return (p('从同一工作点的 DESC 参考平衡出发，用 SIESTA-lyh 重新求解自由边界平衡，检查磁面约束解除后的力平衡、电流分布和磁岛结构。')
                +h('points','按名义体平均比压选择')
                +'<div class="case-points">'+table(['⟨β⟩ · 编号','结果与诊断'],rows,'Case1 的独立工作点')+'</div>'
                +h('guide','读图顺序')
                +p('先看力平衡和数值验证，确认残差集中位置及网格敏感性。再比较剖面和磁力线截面，区分初始化带来的差异和迭代产生的变化。')
                +p('参考边界与磁轴取自'+g.link(g.D,'同一工作点的 DESC 平衡')+'。每个工作点单独归档，不在离散工作点之间插值。'))

    g.render(root,g.TITLES[root],index, '<a href="b02/index.html">0.2% 计算结果 →</a>')
    for key,beta in CASES.items():
        render_case(g,root+'/'+key,beta)


def render_case(g,base,beta):
    h, p, note, table = g.h, g.para, g.note, g.grid
    data = base + '/data/'
    ref = g.read(data+'reference.json')
    stats = g.read(data+'summary.json')
    assert ref['sha256']==stats['reference']['sha256']
    assert ref['sha256'] == '4a8a3327035212209f9a75109e81541032bb4bc406f6da1db0ee2c55cc71fd3e'
    # The DESC display table uses kA. Stop on an inconsistent case assignment.
    j = g.bms.index(beta)
    assert len(ref['currents_A']) == 10
    assert all(abs(float(g.b[i+1][j])*1000 - v)<1e-6 for i,v in enumerate(ref['currents_A']))
    force = g.read(data+'force.json')
    controls = g.read(data+'controls.json')
    phys = g.read(data+'force96.json')
    def records(name):
        with (g.ROOT/data/name).open(encoding='utf8', newline='') as stream:
            return list(csv.DictReader(stream))
    widths = {(r['state'],r['branch']):r for r in records('widths_3_7.csv') if r['level']=='512'}
    def width(st,br):
        return format(float(widths[st,br]['chord_mm']),'.3f')
    def loc(slug):
        return base+('/'+slug if slug else '')
    def nav(slug):
        links = [g.link(g.I,'工作点索引')]
        for s,t in PAGES:
            links.append(f'<strong aria-current="page">{t}</strong>' if s==slug else g.link(loc(s),t))
        return '<nav class="list-of-links" aria-label="计算结果">' + ''.join(links) + '</nav>'
    def plot(name,label):
        return g.figure(name,label,at=base+'/figures')
    def duo(name,caption):
        return '<div class="gallery">'+''.join(plot(name+'_'+s,caption+' · φ = '+phi+'°') for s,phi in [('000','0'),('090','90')])+'</div>'
    def download(f,label):
        return f'<a download href="{g.prefix}{data}{f}">{label}</a>'
    def fmt(x):
        return f'{x*1e6:.4f} × 10⁻⁶' if x>=1e-6 else f'{x*1e7:.4f} × 10⁻⁷'
    def home():
        return (p('<strong>主算例达到迭代上限。</strong> F² 从 2.351 × 10⁻⁶ 降至 4.609 × 10⁻⁷。终态可辨认两支 3/7 岛链和边缘 2/5 结构。岛宽对平衡网格仍然敏感。')
                +g.toc(('result','庞加莱截面'),('run','计算设置'),('input','参考平衡与外场'))
                +h('result','终态庞加莱截面')
                +plot('final_poincare','五个环向截面 · 终态磁力线与参考 LCFS')
                +p('红线为 DESC 最外闭合磁面（LCFS），红十字为参考磁轴，空心圆为终态磁轴估计，灰色虚线为计算壁。总图隔一个起点显示一条轨迹。'+g.link(loc('topology'),'查看完整截面与周期轨道','#cuts')+'。')
                +h('run','迭代与诊断')
                +table(['阶段','F²（程序值）','最低压强 (Pa)','参考 LCFS 内 β (%)'],[
                  [label,fmt(force[run]['fsq']),f"{force[run]['p_min']:.5f}",f"{stats[st]['domains']['inner']['beta_percent']:.6f}"]
                  for label,run,st in [('INIT · 初始化','initial','initial'),('RES · 电阻段末','resist','resist'),('FINAL · 理想段末','ideal','final')]],'SIESTA 三阶段',True)
                +p('REF 表示输入的 DESC 平衡。INIT 由 PCHELMS 根据体电流、线圈和壁面条件重建。RES 含六批人工电阻扩散，每批十个子步。FINAL 从 RES 重启，关闭电阻，再接受 13 次纯理想更新。')
                +table(['项目','主算例'],[
                  ['求解器','SIESTA-lyh '+ref['SIESTA_lyh']+'，自由边界，20 个 MPI 进程，每进程 1 线程'],
                  ['谱与径向网格','NFP = 2，M = 14，每场周期 N = 12。参考域 97 层，外扩 12 层'],
                  ['初始外压','延拓参考边缘压强 0.20666 Pa'],
                  ['数值参数','ETA_FACTOR 初值 0.001，LADD_PERT = F，FTOL = 10⁻¹⁸'],
                  ['求解用时','初始化 18.1 s，电阻段 100.7 s，纯理想段 259.1 s，共约 6 分 18 秒']
                ],'运行条件')
                +h('input','参考平衡与外场')
                +p('采用'+g.link(g.D,'温度和密度单调升高的 Case1 序列','#b02')+'中 0.2% 的自由边界平衡。DESC 0.17.4 导出 193 层 WOUT 接口数据，轴上两个零模电流系数由近轴直接采样外推。参考总环向磁通约 0.145703 Wb。')
                +p('沿用十组线圈的几何和原始单位场，按本工作点电流重新组合磁矢势。网格为 212 × 252 × 80，最后一维覆盖一个场周期。壁面磁矢势与有限线段直接积分的相对 L² 差为 8.22 × 10⁻⁶。')
                +p('沿用原真空室辅助面文件和外扩层数。实际计算壁为第 109 个网格面，随新参考几何重新映射。距参考 LCFS 的三维最短距离为 10.73 mm，距线圈中心线至少 45.35 mm。图中标注的是计算壁。')
                +note('DESC 参考平衡包含独立面电流势，面电流密度 RMS 约 439 A/m。SIESTA 的 WOUT 接口传递体电流，未另施加这层面电流。REF 到 INIT 的差异包含模型和数据转换的影响。'))
    def balance():
        stages=['REF','INIT','RES','FINAL']
        return (p('主算例的力残差平方降低 80.39%，纯理想阶段降低 4.53%。终态 91.71% 的残差贡献集中在 0.9 ≤ ρ ≤ 1，最大单层贡献位于 ρ = 0.98958。')
                +g.toc(('history','程序残差'),('physical','统一物理残差'),('sections','空间分布'))
                +h('history','程序残差与步长')
                +plot('01_force','F² 沿迭代的变化与各径向网格层的贡献')
                +p('F² 取 SIESTA 未作列缩放的 MHD 力残差，由协变与逆变力谱收缩并按体积加权。重构值与六个检查点的存储值相对差均小于 10⁻¹⁴。各坐标分量使用程序各自的定义，不直接求和。')
                +plot('history','磁能、内能、总势能、压强下限、位移与约束误差')
                +p('图中 0 至 5 是每批电阻扩散前的检查点，6 为第六批结束后的重启状态，7 至 19 为纯理想更新。位移图省略零值。六批扩散均被接受，13 次纯理想更新有 12 次因压强约束更换方向。')
                +p('初态到终态，程序归一化的 ∇·B 均方根由 5.354 × 10⁻¹⁴ 变为 5.349 × 10⁻¹⁴，B·∇p 均方根由 1.429 × 10⁻³ 降至 7.378 × 10⁻⁴。')
                +h('physical','在同一网格重算力平衡')
                +p('令 F = J × B − ∇p，J = ∇ × B / μ₀。各区域的相对误差取 ε = ‖F‖₂ / ‖∇p‖₂，分子和分母分别以体积积分。平行分量为 −b·∇p，垂直分量由剩余矢量得到。')
                +table(['区域或指标',*stages],[[title,*[f"{100*phys[z][region]['ratio']:.3f}%" for z in stages]] for title,region in [('0 < ρ < 1','inner'),('0.2 ≤ ρ < 0.9','middle'),('0.9 ≤ ρ < 1','edge')]]+
                  [['内域力密度 RMS (N/m³)',*[f"{phys[z]['inner']['total']:.2f}" for z in stages]]],'统一离散下的力平衡',True)
                +note('REF 经谱截断与径向差分后，近轴误差明显。表中数值只能比较投影到同一网格后的场，不能据此排列 DESC 和 SIESTA 的求解精度。')
                +plot('force_profiles','径向力密度、平行和垂直分量及压强梯度')
                +h('sections','力密度分布')
                +plot('force_sections','φ = 45° 和 90° 截面的 |J × B − ∇p|')
                +p('使用共同的 M = 14、N = 12 谱，ρ = j/96（j = 1 至 95），在交错网格上重算旋度和压强梯度。角采样由 48 × 48 加密到 96 × 96 后，内域 ε 最大绝对变化为 3.06 × 10⁻⁸。'))
    def profiles():
        return (p('在参考几何的同一位置比较。ρ 在参考 LCFS 内为归一化环向磁通的平方根，ρ > 1 标记外扩网格。迭代后同一 ρ 上的点可能属于不同磁岛或磁力线。')
                +g.toc(('pressure','压强'),('current','电流'),('exterior','外域'),('field','磁场'))
                +h('pressure','压强与壳内变化')
                +table(['内域相对 L² 变化','压强 p','环向电流密度 Jφ','磁场矢量 B'],[
                    ['REF → INIT 壳平均','0.01164%','0.2727%','—'],
                    ['REF → FINAL 壳平均','0.02079%','1.6469%','—'],
                    ['INIT → FINAL 壳平均','0.01627%','1.7006%','—'],
                    ['INIT → FINAL 三维体积权重','0.7430%','8.1368%','0.00837%']],'压强、电流和磁场的变化',True)
                +p('壳平均压强按体积加权，环向电流密度按截面积加权。相对变化以箭头左侧的范数归一化。终态压强的壳内标准差在 ρ ≈ 0.807 处达到约 11.6 Pa。')
                +plot('pressure','平均压强、差值、径向导数与角向标准差')
                +duo('thermal','压强与环向体电流')
                +p('β 按 2μ₀∫p dV / ∫B² dV 计算。终态在参考 LCFS 内为 0.200005%，包含外域后为 0.158076%。外域增大了磁能积分，压强积分变化很小。')
                +h('current','电流密度与包围电流')
                +plot('current','环向、平行电流密度及包围电流')
                +p('Jφ 为柱坐标物理分量，J∥ = J·B / |B|，J∥/B = J·B / B²。后两者采用体积权重。REF 仅包含体电流。J∥ 代表总平行电流，不能直接解释为自举电流。')
                +duo('parallel','平行电流和电流密度模')
                +h('exterior','近轴与参考边界外侧')
                +plot('exterior','近轴电流、外压与边界外电流')
                +p('用安培环路和截面积分交叉检查。参考 LCFS 包围电流由 DESC 的 −9.22294 kA 变为 INIT 的 −9.21648 kA、FINAL 的 −9.18281 kA。终态最外安培环包围 −9.24817 kA。除去壁面和 LCFS 网格点，外域 |J| 的 RMS 为 7.88 kA/m²。近轴局部峰值约 414 kA/m²，需留意坐标轴附近的离散误差。')
                +p('原角网格终态最低压强为 0.01748 Pa。加密至 193 × 320 点后，最低值为 0.01171 Pa，位于 ρ = 1.00521、u = 167.81°、φ = 118.13°。该采样未检出负压。')
                +h('field','磁场强度')
                +plot('field_strength','磁场强度与局部差异'))

    def topology():
        return (p('参考序列的有理面筛查限定在 0.2 ≤ ρ ≤ 0.9。本点的主要边缘结构位于该区间之外，主体区另有两支 3/7 共振。这两项应分别判断。')
                +g.toc(('cuts','五截面'),('iota','旋转变换'),('islands','3/7 岛链'),('edge','2/5 边缘'),('escape','磁轴与出界'),('spectrum','法向场与频谱'))
                +h('cuts','磁力线截面')
                +p('实线表示同一几何位置的 DESC 参考 LCFS，虚线为真空室计算壁。轴位置见图例。初末态使用相同的起点、环向角和物理尺度。点击图片后可切换到相邻图片。')
                +plot('comparison','初末态对照 · φ = 45° 和 90°')
                +duo_states()
                +g.sub('终态的完整起点集')
                +'<div class="gallery surfaces">'+''.join(plot('section_'+str(i),'φ = '+v+'°') for i,v in enumerate(['0','22.5','45','67.5','90']))+'</div>'
                +plot('poincare_rho_u','φ = 0° · 在参考网格坐标上展开')
                +h('iota','旋转变换和磁剪切')
                +p('DESC 与 WOUT 的极角方向相反，图中比较 |ι|。对追满全程的磁力线，围绕估计磁轴展开截面极角，按每个完整环向圈统计加权绕转数。横坐标为沿线 ρ 的中位数。未完成的轨迹单独计数。')
                +plot('transform','有限程绕转、3/7 附近的细节、参考磁剪切和前后半程差')
                +p('磁剪切 ŝ = −(ρ/ι) dι/dρ 仅在 DESC 嵌套磁面上给出。有限时间绕转可能锁定到有理数，也可能随积分长度变化。岛区与未确认的磁面不作连续剖面求导。')
                +h('islands','两支 3/7 周期轨道')
                +p('以一个场周期为一次映射 P。对能在 q 个场周期后返回的轨道，检查其绕转、提前闭合和返回误差。用 Greene 留数 ℛ = [2 − tr D(Pᵠ)] / 4 分类。这里 O 表示椭圆型，X 表示普通双曲型。')
                +plot('periodic_3_7','φ = 0° · 两支周期轨道的 O 点和 X 点')
                +p('NFP = 2。3/7 轨道经 14 个场周期闭合，共绕环向 7 圈、极向 3 圈，对应全环 m/n = 14/6。终态内支 O、X 的留数约为 +0.000368、−0.000376，外支为 +0.000693、−0.000715。')
                +table(['分支','终态 O 点 ρ','局部全宽 Δρ','初态 (mm)','终态 (mm)'],
                  [[label,f"{float(widths['final',br]['rho_O']):.5f}",f"{float(widths['final',br]['width_rho']):.5f}",width('initial',br),width('final',br)] for label,br in [('内支','inner'),('外支','outer')]],'φ = 0° 截面中的局部磁岛全宽',True)
                +p('在 φ = 0° 过 O 点的固定 u 射线上，取相邻 X 点流形的两侧首交点，用 R–Z 弦长定义局部全宽。内支 u 约 −13.45°，外支 u = 0°。改变起始扰量，并用反向追踪复核。')
                +note('两支全宽均接近或小于局部网格间距。'+g.link(loc('checks'),'加密网格对照','#resolution')+'显示宽度变化明显。表中仅报告离散磁场的局部估计。')
                +h('edge','边缘 2/5 共振')
                +plot('edge_2_5','φ = 0° · 边缘五岛结构与参考 LCFS')
                +p('2/5 与 4/10 是同一有理值。DESC 中的 |ι| = 2/5 位于 ρ ≈ 0.99981。SIESTA 中本组轨道的最小返回周期为 5 个场周期，利用场周期对称性时对应 2.5 个完整环向圈和 1 个极向圈。回到同一物理点需要 5 个完整环向圈。全环记号为 m/n = 5/2。')
                +p('终态在 φ = 0° 的对称线上，u = 180° 的 O 点位于 ρ = 1.01018，ℛ = +0.05135。u = 0° 的 X 点位于 ρ = 0.97302，ℛ = −0.05591。未获得稳定的成对流形交点，边缘全宽留空。两组 3/7 位于非单调旋转变换的不同分支，局部截线方向也不同，未将这些宽度直接代入 Chirikov 重叠参数。近轴还出现两条同绕转的双曲轨道，不能单凭这两条轨道识别一对 O/X。')
                +p('在 φ = 0°、90° 和 u = 0°、180° 的四条对称线上，以 Δρ = 0.002 扫描 0.012 至 1.114。未找到 4/9、4/8、4/7 的匹配周期轨道。该扫描不能排除其他起始相位或尺度更小的结构。')
                +h('escape','磁轴、轨迹范围和计算边界')
                +plot('axis_retention','相对 DESC 的磁轴偏移、追踪圈数与径向跨度')
                +p('初态和终态估计磁轴相对参考轴的最大位移分别约 0.141 和 0.201 mm。轴位于最内半网格以内，采用局部返回映射拟合。改变拟合范围引入的最大差分别约 0.048 和 0.057 mm。')
                +plot('exit_map','双向首次离开磁场插值区的时间 · 单位为场周期')
                +p('边缘另布置 11,200 个起点，正反各追踪 32 个场周期。6,094 个起点双向均追满上限。最外可插值层 ρ = 1.11979，计算壁在 ρ = 1.125。到达插值上限不能推断实际撞壁位置或壁间连接长度。有限圈数内未出界也不能证明构成完整磁面，因此暂不报告真实 LCFS、闭合体积和随机层宽度。')
                +h('spectrum','参考面法向场和共振谱')
                +plot('normal','参考面法向场的面积均方根、径向谐波及三个参考面的二维分布')
                +p('法向场 Bₙ = B·n 取参考面外法线。终态在参考 LCFS 上的 Bₙ/|B| 面积均方根约 0.0485%。下排色标分别取各自范围。参考面的法向场包含几何位移的影响。')
                +p('上排右图将 dρ/dφ = (B·∇ρ)/(B·∇φ) 在参考直磁力线角 θ* = u + λ 下分解，使用相位 mθ* − nφ，包含角度变换的雅可比。实谐波幅值为复系数模的两倍，n 按全环计。虚线标注参考 3/7 面。此谱与 |B| 谱、原始法向场谱的物理含义不同。'))

    def duo_states():
        return '<div class="gallery">'+plot('initial_poincare','初始化 · 五截面')+plot('final_poincare','终态 · 五截面')+'</div>'

    def checks():
        return (p('把平衡离散误差与磁力线积分误差分开评估。只有相同迭代阶段的结果用于横向对照。')
                +h('resolution','网格与电阻参数')
                +plot('controls','六批更新结束后的 F² 和 3/7 椭圆轨道的 Greene 留数')
                +table(['算例','F²','内支全宽 (mm)','外支全宽 (mm)'],
                  [[title,fmt(controls[run]['fsq']),width(run,'inner'),width(run,'outer')] for title,run in [('主网格','resist'),('三倍初始电阻','eta3'),('加密网格','fine6')]],'电阻段末对照',True)
                +p('主网格 M = 14，N = 12，径向 97 + 12 层。加密网格 M = 18，N = 12，径向 129 + 16 层，两者外边界网格坐标均为 1.125。m = 14 位于主算例的极向截断上限，外支岛宽随平衡分辨率变化最大。')
                +p('将 ETA_FACTOR 初值从 0.001 提高至 0.003 后，内域磁场矢量的相对 L² 差为 1.04 × 10⁻⁶，环向电流密度壳平均差为 0.063%。主算例保留较小的人工扩散。只有主算例继续进行了 13 次纯理想更新。')
                +h('tracking','磁力线积分与插值')
                +p('以物理环向角为自变量，用雅可比加权的逆变磁场分量求 dρ/dφ 和 du/dφ。保留存储角谱，按离散散度约束重建半网格间径向磁通。RK4 每场周期 512 步，步长 0.3515625°，最长 512 个场周期，即 256 个完整环向圈。')
                +table(['终态验证项目','结果'],[
                   ['主追踪的 309 个起点','244 条追满。ρ₀ ≤ 0.9 有 211/217 条，0.9 < ρ₀ ≤ 1 有 21/44 条'],
                   ['每场周期 256 与 512 步','终止分类一致，同序落点距离第 95 百分位为 2.81 × 10⁻⁸ m'],
                   ['正反各四个场周期','回程误差第 99 百分位为 8.51 × 10⁻¹² m'],
                   ['DOP853 独立积分','8 个起点的单周期最大偏差为 3.30 × 10⁻¹¹ m'],
                   ['单周期磁通面积相对误差','第 95 百分位在主体区约 4.58 × 10⁻⁸，边缘约 9.28 × 10⁻⁷'],
                   ['另一种保散度径向插值','终止分类一致，同序落点距离第 95 百分位为 2.17 mm'],
                   ['边缘双向出界图单独复核','每周期 128 步与 256 步比较，2,304 次方向对照中 1 次分类变化']
                ],'磁力线追踪的数值敏感性')
                +p('长程同序落点差包含相位积累。换用另一种插值后，主网格终态的两支局部全宽约为 2.168 和 1.892 mm。该差异小于平衡网格改变带来的差异。')
                +h('limits','结论的适用范围')
                +p('当前可以识别离散场中的周期结构。力平衡未收敛，参考面电流处理、近轴离散、外域电流及平衡网格尚有影响。单一比压点无法确定连续升压过程中的磁岛演化。'))

    def files():
        groups=[
            ('inputs','主算例与对照输入',[
                ('reference.json','参考平衡校验值、线圈权重和电流'),('initial.jcf','初始化'),('resist.jcf','电阻段'),('ideal.jcf','纯理想段'),
                ('vessel_full.dat','真空室辅助面'),('fine.jcf','加密初始化'),('fine6.jcf','加密电阻段'),('eta3.jcf','三倍初始电阻')]),
            ('field','力平衡与剖面',[
                ('iteration.csv','逐步能量与误差'),('force_history.csv','电阻前后 F²'),('force_radial.csv','各层残差贡献'),('force.json','主算例三阶段'),('controls.json','六组检查点'),
                ('radial96.csv','共同离散的力分量'),('force96.json','分区残差'),('pressure.csv','压强及导数'),('current.csv','电流剖面'),('summary.json','壳平均和体积积分')]),
            ('lines','磁力线与磁岛',[
                ('normal_rms.csv','参考面法向场'),('radial_harmonics.csv','径向谐波'),('normal_checks.json','角向采样验证'),('transform_ref.csv','参考旋转变换与磁剪切'),
                ('residues_3_7.csv','3/7 留数'),('widths_3_7.csv','3/7 局部全宽'),('residues_2_5.csv','2/5 留数'),
                ('exit_map.csv.gz','双向首次出界时间'),('exit_by_radius.csv','分层计数'),('exit_check.json','出界图加密复核')])]
        for stage,title in [('initial','初始化'),('final','纯理想终态')]:
            groups.append((stage,title+'的轨迹记录',[(stage+'_'+file,label) for file,label in [
              ('axis.csv','拟合磁轴'),('transform.csv','绕拟合磁轴的几何角绕转'),('winding.csv','参考网格角绕转'),('residues.csv','留数复核'),('tracing.json','轨迹收敛检查')]]))
        manifest = {name for _,__,xs in groups for name,_ in xs}
        assert manifest == {f.name for f in (g.ROOT/data).iterdir() if not f.name.startswith('.')}, manifest
        return (p('各表保留原始精度，长度使用 m 或表头注明的 mm，压强为 Pa，电流密度为 A/m²。角度、状态与积分上限见各字段。REF_RAW 和 REF_RAW4 为不施加主谱截断的差分对照。缺失值表示没有对应采样。')
             +note('网页提供运行参数与诊断数据。HDF5 参考平衡、WOUT、MGRID、完整检查点和逐条落点保留在计算服务器。仅下载参数文件无法独立重跑。')
             +''.join(h(slug,title)+g.items(*(download(name,desc)+'　<code>'+escape(name)+'</code>' for name,desc in rows)) for slug,title,rows in groups))
    functions = [home,balance,profiles,topology,checks,files]
    for i,((slug,title),fn) in enumerate(zip(PAGES,functions)):
        g.prefix = '../' * len(loc(slug).split('/'))
        more = g.link(loc(PAGES[i+1][0]),'下一节 · '+PAGES[i+1][1]+' →') if i+1<len(PAGES) else g.link(g.I,'返回工作点索引')
        g.render(loc(slug),'SIESTA · '+beta+' · '+title,lambda:nav(slug)+fn(),more)
