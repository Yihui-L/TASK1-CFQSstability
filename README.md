# CFQS 低比压平衡与稳定性研究

[进入 CFQS 研究网站](https://yihui-l.github.io/TASK1-CFQSstability/)

| 栏目 | 内容 |
| --- | --- |
| [剖面形状控制公式](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/%E5%89%96%E9%9D%A2%E5%BD%A2%E7%8A%B6%E6%8E%A7%E5%88%B6%E5%85%AC%E5%BC%8F/) | 温度、密度与总压强的关系，六组剖面参数 |
| [DESC 数值精度](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/DESC%E6%95%B0%E5%80%BC%E7%B2%BE%E5%BA%A6/) | 平衡、面电流、四项残差和后处理的统一设置 |
| [自由边界指标校准](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/%E8%87%AA%E7%94%B1%E8%BE%B9%E7%95%8C%E6%8C%87%E6%A0%87%E6%A0%A1%E5%87%86/) | 同一 LCFS 上 CFQS 与 NCSX 的 VMEC、DESC 对照 |
| [CFQS 真空场优化](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/CFQS%E7%9C%9F%E7%A9%BA%E5%9C%BA%E4%BC%98%E5%8C%96/) | 有效波纹度、QA 误差、磁井和 Boozer 场强的变化 |
| [Case1 · 参考平衡 DESC](https://yihui-l.github.io/TASK1-CFQSstability/Case1/%E5%8F%82%E8%80%83%E5%B9%B3%E8%A1%A1DESC/) | 七个工作点的温密变化、有理面筛查、平衡参数、磁面与径向剖面 |
| [Case1 · 参考平衡 SIESTA](https://yihui-l.github.io/TASK1-CFQSstability/Case1/%E5%8F%82%E8%80%83%E5%B9%B3%E8%A1%A1SIESTA/) | [0.2%](https://yihui-l.github.io/TASK1-CFQSstability/Case1/%E5%8F%82%E8%80%83%E5%B9%B3%E8%A1%A1SIESTA/b02/)、[1.4%](https://yihui-l.github.io/TASK1-CFQSstability/Case1/%E5%8F%82%E8%80%83%E5%B9%B3%E8%A1%A1SIESTA/b14/) 自由边界计算，真空室、力平衡、压强与电流剖面、终态磁场拓扑及追踪验证 |

Case1 的名义体平均比压从 0.2% 增至 1.4%，芯部密度和温度均逐点升高。七个 DESC 参考平衡在 0.2 ≤ ρ ≤ 0.9 内均避开 |ι| = 4/10、4/9、4/8 和 4/7。各点独立求解，尚未验证连续升压中的磁岛演化。

气球模统计仅计入 Mercier 判据为正的采样面。在 1.4% 平衡的 37 个有效面中，10 个磁面的局部理想气球模本征值为正。

[数据准备](数据准备/) 与 [Case1](Case1/) 至 [Case6](Case6/) 对应网站的七个一级目录。Case2 至 Case6 预留。SIESTA 按工作点分别存放图表、数值诊断与运行参数。求解器和原始平衡文件另行保存。

[Source-Code](Source-Code/) 保存静态站点生成器、样式、搜索脚本和字体许可。GitHub Pages 从 main 分支根目录发布。在本目录用 Python 3.9 或更高版本执行 `python3 Source-Code/build.py` 重建页面，执行 `python3 -m http.server 8000` 后访问 [本地首页](http://localhost:8000/)。
