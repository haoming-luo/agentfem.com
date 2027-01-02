// Keep the install-only prompt aligned with the public README and agentfem.json.
const docs = 'https://haoming-luo.github.io/agentfem/';

export function startContent(zh) {
  const t = (en, cn) => zh ? cn : en;
  const quickstart = docs + t('get_started/', 'get_started/zh/');
  const topic = (href, enTitle, cnTitle, enSummary, cnSummary) => ({
    title: t(enTitle, cnTitle),
    summary: t(enSummary, cnSummary),
    href,
  });
  return {
    prompt: t(
      `Follow ${docs}agentfem.json to install AgentFEM.
Use an existing environment if it’s compatible. For a fresh install on Windows x64, use native Conda.
Run agentfem doctor --json. Report the AgentFEM version, the environment path and whether the solver is ready. Do not create a project or run a simulation.`,
      `请按照 ${docs}agentfem.json 的说明安装 AgentFEM。
优先使用已有的兼容环境。在 Windows x64 上首次安装时，请使用原生 Conda 环境。
安装后运行 agentfem doctor --json，告诉我 AgentFEM 版本、环境路径和求解器是否就绪。先不要创建工程或运行算例。`
    ),
    simulation: t(
      'Run the built-in AgentFEM cantilever example in a new folder and show me how the beam bends under load.',
      '请在新文件夹里运行 AgentFEM 自带的悬臂梁算例，画出梁受力后的形状。'
    ),
    topics: [
      topic(quickstart + t('#first-project', '#_3'),
        'Run a Cantilever Test', '悬臂梁算例',
        'Run the cantilever example and view the deformed beam.',
        '运行悬臂梁算例，查看梁受力后的变形。'),
      topic(docs + 'guide/case_writing/',
        'Write a Finite Element Model', '编写有限元模型',
        'Define the material, supports and loads in case.py. Specify what to measure and where.',
        '在 case.py 中定义材料、支承和载荷，指定测点和要提取的物理量。'),
      topic(docs + 'guide/transient_heat_workflow/',
        'Simulate Transient Heat Transfer', '瞬态热传导',
        'Track the temperature at the center of a cooling solid and compare the solution with an analytical reference.',
        '记录冷却过程中固体中心的温度变化，将数值解与解析解对照。'),
      topic(docs + 'workflow_usability/',
        'Compare Two Runs', '对比两次计算结果',
        'Inspect saved results, choose a quantity to compare and set a tolerance for the difference.',
        '从两次计算的结果中选出要比较的物理量，设定允许的偏差。'),
      topic(docs + 'agents/mcp/',
        'Connect an AI Agent', '接入 AI 智能体',
        'Set up MCP for Codex or Claude and choose which project directory the agent can access.',
        '通过 MCP 连接 Codex 或 Claude，指定智能体可访问的工程目录。'),
      topic(docs + 'guide/simulation_to_learning/',
        'Build a Training Dataset', '从仿真结果构建训练集',
        'Vary model parameters, filter runs by acceptance criteria and load the data into NumPy or PyTorch.',
        '改变模型参数，按验收条件筛选计算结果，再将数据导入 NumPy 或 PyTorch。'),
    ],
  };
}
