// English and Chinese copy travel with the frozen release, never with "latest".
export default {
 version:'0.6.3', date:'2026-12-31', publishedAt:'2026-12-31T13:00:11Z',
 title:['CAE Verification at Scale','大规模工程仿真验证'],
 subtitle:['With Cast3M Benchmarks','基于 Cast3M 基准算例'],
 intro:['75 runnable projects. All 266 scientific checks passed on both macOS and Linux.','75 个可复算工程。macOS 与 Linux 各通过全部 266 项科学验证。'],
 artwork:{file:'hero-1344.webp',sizes:[784,1344,2240].map(w=>['hero-'+w+'.webp',w]),positions:'positions.csv',focus:'fsi4'},
 share:'Universe.png',
 caption:['15 projects, each on its own scale. Centre: normalized pressure in the water between two concentric cylindrical shells (fsi4, mode 2).','15 个工程分别按各自比例显示。中心为两层同心圆柱壳之间的归一化水压场（fsi4，第二阶振型）。'],
 alt:['Fifteen simulation results. At the centre, a complete ring of water between two cylindrical shells is coloured by pressure.','15 个仿真结果。中心两层圆柱壳之间的完整环形水域按压力着色。'],
 video:{
  file:'Playback.mp4', poster:'Motion.png',
  title:['Physics in Motion','振型中的流固耦合'],
  body:['Water fills the ring between two cylindrical shells. Colour shows water pressure. Compare how the inner and outer walls move in the first two modes. The final clip shows a cantilever plate twisting.','两层圆柱壳之间的环形空间充满水，颜色表示水压。对比前两阶振型，观察内外壳的相对运动。最后一段展示悬臂薄板的扭转。'],
  note:['Computed modes. Motion and playback speed are scaled for viewing.','计算振型回放。振幅和播放速度为展示而调整。'],
  chapters:[['fsi4',0,'18.65 Hz','First mode','第一阶振型'],['fsi4',4,'56.05 Hz','Second mode','第二阶振型'],['dyna9',8,'1,183.88 Hz','Plate torsion','薄板扭转']]
 },
 comparison:{
  title:['What Does a Pass Mean?','收敛了，结果就对吗？'],
  body:['In a separate heat conduction test, we left a term out of the boundary temperature for quadratic elements. All 30 solves converged. Comparing the temperature field with the analytical solution caught all 10 affected results.','在一组独立的导热试验中，我们故意在二次单元的边界温度中漏掉一项。30 次求解全部收敛。把温度场与解析解逐点对照，才找出受影响的 10 次。'],
  link:'docs/release_063.md#run-an-independent-check',
  label:['Repeat the heat test','复现导热试验'],
  rows:[['Solver converged','求解收敛',30],['Field matched','温度场符合解析解',20]],
  total:30
 },
 atlas:{
  projects:75, checks:266, initial:'dyna9',
  groups:{A:['Structures','结构'],B:['Dynamics','动力学'],C:['Plasticity & creep','塑性与蠕变'],D:['Fracture & damage','断裂与损伤'],E:['Heat & interfaces','传热与界面']},
  units:{dyna9:'Hz',fsi4:'Hz',plas8:'N'},
  limits:{dyna9:0.01}
 },
 changes:[
  ['Mixed solids','混合实体单元','Solve for displacement and pressure together in nearly incompressible solids.','在近不可压缩实体中联合求解位移与压力。','docs/reference/solid_verification_extensions.md'],
  ['Laminates and vibration','层合结构与振动','Define material and orientation by ply. Isolate vibration modes under constraints.','逐层定义材料和方向，提取约束下的振动模态。','docs/reference/solid_verification_extensions.md'],
  ['Heat transfer','传热','Compare three cell-centred finite-volume methods and check heat balance across cell faces.','对比三种单元中心有限体积方法，核对单元面间的热量平衡。','docs/guide/cell_heat.md'],
  ['Deformed geometry','变形场输出','Colour the deformed mesh by stress or velocity while keeping distinct displacements on either side of a joint.','按应力或速度为变形网格着色，保留接缝两侧各自的位移。','docs/guide/results.md'],
  ['Sheet forming','板料成形','The experimental one-point Q4 shell tracks through-thickness plastic history during sliding and unloading.','实验性单点积分 Q4 壳可在滑动与卸载中追踪厚度方向的塑性历史。','docs/reference/plastic_shell_development.md']
 ],
 exercise:{
  project:'plas8',
  title:['How Much Force Does It Take?','抬起薄板需要多大的力？'],
  body:['The model prescribes a 10 cm lift. The calculated reaction is 2.696 MN, about 7.8% above the 2.50 MN plastic limit load. What changes if you lift it just 1 mm?','将板端抬高 10 cm，求得反力为 2.696 MN，与 2.50 MN 的理论塑性极限载荷相差约 7.8%。如果只抬高 1 mm 呢？'],
  prompt:['Run plas8 and record F_end. Predict the reaction at 1 mm lift. In a copy of case.py, change only the prescribed z displacement named "tip" from 0.1 m to 0.001 m. Use a new run ID. Compare F_end with 3EIδ/L³ and inspect the equivalent plastic strain for yielding. Is the plastic limit still the right check?','运行 plas8，记录 F_end。先预测抬高 1 mm 时的反力。在 case.py 副本中，仅将名为“tip”的 z 向位移从 0.1 m 改为 0.001 m。用新运行号复算，将 F_end 与 3EIδ/L³ 比较，查看等效塑性应变判断是否屈服。塑性极限载荷是否仍适合作为判据？'],
  note:['Archived example · Equivalent plastic strain, displacement ×38.','工程存档 · 等效塑性应变，位移放大 38 倍。']
 },
 sources:[
  ['Source index · 164 Cast3M input decks','原始输入索引 · 164 份 Cast3M 文件','validation/cast3m/ledger.tsv'],
  ['Verification record','验证记录','validation/cast3m/evidence/2026-12-31-freeze/README.md'],
  ['Field and geometry key','场量与几何说明','./Figures.csv']
 ],
 credit:['This release draws on Cast3M’s longstanding collection of public benchmarks.','本版参考了 Cast3M 多年积累的公开基准算例。']
};
