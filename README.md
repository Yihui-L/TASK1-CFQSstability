# CFQS 低比压平衡与稳定性研究

[进入 CFQS 研究网站](https://yihui-l.github.io/TASK1-CFQSstability/)

| 栏目 | 内容 |
| --- | --- |
| [剖面形状控制公式](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/%E5%89%96%E9%9D%A2%E5%BD%A2%E7%8A%B6%E6%8E%A7%E5%88%B6%E5%85%AC%E5%BC%8F/) | 温度、密度与总压强的关系，六组剖面参数 |
| [DESC 数值精度](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/DESC%E6%95%B0%E5%80%BC%E7%B2%BE%E5%BA%A6/) | 平衡、面电流、四项残差和后处理的统一设置 |
| [自由边界指标校准](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/%E8%87%AA%E7%94%B1%E8%BE%B9%E7%95%8C%E6%8C%87%E6%A0%87%E6%A0%A1%E5%87%86/) | 同一 LCFS 上 CFQS 与 NCSX 的 VMEC、DESC 对照 |
| [CFQS 真空场优化](https://yihui-l.github.io/TASK1-CFQSstability/%E6%95%B0%E6%8D%AE%E5%87%86%E5%A4%87/CFQS%E7%9C%9F%E7%A9%BA%E5%9C%BA%E4%BC%98%E5%8C%96/) | 有效波纹度、QA 误差、磁井和 Boozer 场强的变化 |
| [Case1 · 参考平衡 DESC](https://yihui-l.github.io/TASK1-CFQSstability/Case1/%E5%8F%82%E8%80%83%E5%B9%B3%E8%A1%A1DESC/) | 名义体平均比压 0.2% 至 1.4% 的七点表格、磁面与径向剖面 |

各工作点独立求解。旋转变换穿越位置不能用来直接确定磁岛宽度。气球模图仅显示 Mercier 判据为正的采样面。

[数据准备](数据准备/) 与 [Case1](Case1/) 至 [Case6](Case6/) 对应网站的七个一级目录。Case1 的 SIESTA 栏目与 Case2 至 Case6 预留。仓库提供网页所用图表，未附求解器与原始平衡文件。

[Source-Code](Source-Code/) 保存静态站点生成器、样式、搜索脚本和字体许可。GitHub Pages 从 main 分支根目录发布。在本目录用 Python 3.9 或更高版本执行 `python3 Source-Code/build.py` 重建页面，执行 `python3 -m http.server 8000` 后访问 [本地首页](http://localhost:8000/)。
