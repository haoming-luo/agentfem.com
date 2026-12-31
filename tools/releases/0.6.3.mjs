// English and Chinese copy travel with the frozen release, never with "latest".
export default {
 version:'0.6.3', date:'2026-12-31', publishedAt:'2026-12-31T13:00:11Z',
 title:['CAE Verification at Scale','大规模工程仿真验证'],
 subtitle:['With Cast3M Benchmarks','基于 Cast3M 基准算例'],
 intro:['AgentFEM passed all 266 checks on both macOS and Linux across 75 Cast3M projects in five disciplines.','5 大类、75 个工程案例，macOS 和 Linux 各通过 266 项验证。'],
 artwork:{file:'hero-1344.webp',sizes:[784,1344,2240].map(w=>['hero-'+w+'.webp',w]),positions:'positions.csv',focus:'fsi4'},
 share:'Universe.png',
 alt:['Simulation results from the benchmark library, including water pressure between two flexible shells.','验证案例中的仿真结果，中央为两层筒壁之间的水压分布。'],
 video:{
  file:'Playback.mp4', poster:'Motion.png',
  title:['Physics in Motion','仿真回放'],
  chapters:[[0,'First mode','一阶振动'],[4,'Second mode','二阶振动'],[8,'Plate twist','薄板扭转']]
 },
 atlas:{
  projects:75, checks:266,
  groups:{A:['Structures','结构'],B:['Dynamics','动力学'],C:['Plasticity & creep','塑性与蠕变'],D:['Fracture & damage','断裂与损伤'],E:['Heat & interfaces','传热与界面']},
  limits:{dyna9:0.01}
 },
 credit:['This release draws on Cast3M’s longstanding collection of public benchmarks.','本版参考了 Cast3M 多年积累的公开基准算例。']
};
