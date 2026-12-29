// Each language: engineering question, model and loading, solve and readout, comparison quantity.
export const copy = {
 plas8: {
  zh:['悬臂板的弹塑性弯曲','约束长板的一端，将另一端逐步抬高 10 厘米。此时需要多大的力？','用壳单元模拟板的弯曲，分层计算塑性应变，求出加载端的总反力。','加载端反力'],
  en:['End Reaction in Elastoplastic Shell Bending','Find the final reaction as one end of a shell strip is lifted in steps while the other is fixed.','Track plastic strain through the shell layers and read the reaction at the lifted edge.','Final reaction']
 },
 dyna7: {
  zh:['环形槽内液体的晃动频率','环形槽内的液面起伏时，沿圆周可以出现一对或三对波峰和波谷。求这两种晃动的固有频率。','计算液面的振型及对应频率。动画按相同相位播放，便于比较液面形状。','两种振型的频率'],
  en:['Liquid Sloshing Frequencies in an Annular Tank','Solve for surface modes with one and three crests around a narrow ring.','Compare their natural frequencies. The animation matches phase, not elapsed time.','Both frequencies']
 },
 dyna9: {
  zh:['悬臂薄板的模态分析','薄板一边固定，其余三边自由。求薄板垂直于板面振动时的固有频率和振型。','用壳单元建立薄板模型，计算前四阶振型，核对最低固有频率。','基频'],
  en:['Natural Frequencies and Mode Shapes of a Cantilever Plate','Find the transverse vibration modes of a plate with one clamped edge and three free edges.','Compute four transverse modes with shell elements and compare the lowest frequency.','Fundamental frequency']
 },
 vibr13: {
  zh:['轴向拉力下悬臂管的弯曲振动','将管子一端固定，在另一端沿轴向施加 150 N 的拉力，求管子横向振动的固有频率。','先计算管子受拉后的应力，再求前三阶弯曲振型和相应的频率。','一阶弯曲频率'],
  en:['Bending Modes of a Cantilever Tube Under Tension','Find the bending frequencies of a cantilever tube under 150 N of axial tension.','Solve for the first three bending modes under preload and check the lowest frequency.','First bending frequency']
 },
 tran8: {
  zh:['细杆的瞬态热传导','细杆右端的温度先升后降，变化曲线为半个正弦波。求第 32 秒时杆内 C 点的温度。','逐步计算沿杆长的温度分布，记录 C 点的温度变化。','C 点温度'],
  en:['Transient Heat Conduction in a Bar Under a Thermal Pulse','Find the temperature at C after 32 seconds given a half-sine temperature pulse at the right end.','Solve for the temperature along the bar over time and sample point C at 32 seconds.','Temperature at C']
 },
 test_sif_2d: {
  zh:['中心裂纹板受拉时的应力强度因子','平板中央有一道裂纹。沿垂直于裂纹的方向拉伸平板，求裂纹尖端的Ⅰ型应力强度因子。','在裂纹尖端附近加密网格，计算裂纹张开时尖端周围的应力分布。','Ⅰ型应力强度因子'],
  en:['Mode I Stress Intensity in a Center-Cracked Plate','Find the stress intensity at the crack tip as tension opens a central crack in the plate.','Refine the mesh around the crack tips and compute the mode I stress intensity factor.','Refined-mesh KⅠ']
 },
 elas17: {
  zh:['局部加热与外力作用下的桁架变形','固定桁架左端，在节点 P1 施加向上的力，同时加热杆件 L3。求 P1 的竖向位移。','用六根杆件建立桁架模型，同时考虑杆件热膨胀和外力引起的变形。','P1 点的竖向位移'],
  en:['Truss Deflection Under Local Heating and Load','Find the deflection at P1 with the left nodes fixed, an upward force at P1 and heating in member L3.','Solve for the combined effect of thermal expansion and loading on vertical motion at P1.','Vertical motion at P1']
 },
 Contact3Djeu: {
  zh:['立方体与刚性平面的无摩擦接触','立方体与刚性平面之间留有间隙。将立方体向下压，求压紧时的接触力。','在一个增量内施加全部位移，用罚法计算闭合后的反力。','最终接触力'],
  en:['Frictionless Contact Between a Cube and a Rigid Plane','Find the reaction as a cube closes an initial gap and presses against a rigid plane.','Apply the full displacement in one increment. Use penalty contact to measure the final reaction. Only the cube deforms.','Final reaction']
 },
 dyna_nl3_cea: {
  zh:['随动压力下悬臂梁的振动','梁端受到的压力始终垂直于端面。解除梁端约束后，求梁端竖向位移的最大绝对值。','用等效受压面模拟梁端。随梁端转动更新压力方向和受压面积，计算竖向位移随时间的变化。','梁端竖向位移的最大绝对值'],
  en:['Transient Response of a Cantilever Under Follower Pressure','Find the peak displacement of the released beam tip under pressure that follows its rotation.','On an equivalent tip patch, update the pressure direction and loaded area as the tip rotates. Track the peak absolute Y displacement.','Peak tip displacement']
 },
 reprise_1: {
  zh:['杆件热膨胀与续算验证','同一根杆经历相同的温度变化，中途暂停再继续计算，最终的伸长量会变吗？','一次连续算完，另一次从第 5 步保存的状态接着算。比较两次结果，再用热膨胀公式核对。','最终伸长量'],
  en:['Thermal Expansion After a Simulation Restart','Does restarting the simulation change how far the bar expands under the same heating schedule?','Compare an uninterrupted run with one restarted at step 5. Check both against the thermal expansion formula.','Final extension']
 }
}
