// The labs and the downloadable checkpoints have distinct evaluation protocols.
export function researchContent(zh) {
  const t = (en, cn) => zh ? cn : en;
  const lab = 'https://lab.haoming-luo.com/';
  const resources = (data, model) => [
    {label: t('Dataset', '数据集'), href: 'https://huggingface.co/datasets/HaomingLuo/AgentFEM-' + data},
    {label: t('Model', '模型'), href: 'https://huggingface.co/HaomingLuo/AgentFEM-' + model},
  ];
  return [
    {
      id: 'gino',
      title: t('Neural Operators for Bracket Design', '用神经算子预测支架变形'),
      summary: t(
        'How much farther does a bracket deflect under the same load when its arms are thinner? Compare precomputed designs in the lab, or download the hybrid GINO model to predict surface displacements for new brackets in the same family.',
        '把支架的两臂做薄一些，同样的载荷会让承载面多下沉多少？在实验室里可以对比已算好的方案，也可以下载 GINO 混合模型，预测同类新设计的表面位移。'
      ),
      href: lab + 'structural-design/',
      links: resources('Bracket-Elasticity', 'GINO-Bracket-128'),
    },
    {
      id: 'denim',
      title: t('How Metals Remember Past Loads', '金属的加载历史与神经本构'),
      summary: t(
        'Reversing the load on a metal can produce compressive stress at a strain that previously put it in tension. DENIM retains the equations of elastoplasticity and uses a neural network to learn the hardening law from simulated loading histories.',
        '金属先受拉再受压，两次达到相同应变时，应力却可能一正一负。神经本构模型 DENIM 保留弹塑性方程，用神经网络从仿真数据中学习材料的硬化规律。'
      ),
      href: lab + 'material-memory/?lang=' + t('en', 'zh'),
      links: resources('Material-Loading-Memory', 'DENIM'),
    },
    {
      id: 'morph',
      title: t('Inverse Design of Flexible Rods', '柔性杆的形状逆向设计'),
      summary: t(
        'Draw a target curve and the lab adjusts the intrinsic curvature of three sections of a flexible rod to fit it. A mechanics solver computes the planar equilibrium shape so you can see where the rod falls short of the target.',
        '画出一条目标曲线，程序会反推柔性杆上三个区段各自需要的自然曲率。力学求解器在浏览器里算出杆在平面内的平衡形状，方便逐段对照它与目标曲线的偏差。'
      ),
      href: lab + 'morph/',
      links: resources('Programmable-Soft-Rods', 'Morph-Rod-Surrogates'),
    },
  ];
}
