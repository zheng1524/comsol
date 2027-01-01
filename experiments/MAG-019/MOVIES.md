# MAG-019　关键运动同步回放

五组回放取自本批 13 个已完成的 COMSOL 工况。每组内固定世界相机和比例，左为俯视，右为侧视。X 向前，Y 向初始左侧，Z 向上。世界坐标的 Y 为负时，机器人相对出发方向向右移动。红点是质心，白边箭头是 PCB 纵轴，红色轨迹上的小点是各圈末的位置。磁芯和刚件叠加显示以便查看内部运动。

每条轨迹以各自起转时刻计位移，初始画面已经过两个周期的静磁预加载，绝对位置可能不同。左栏“机体左移”用逐毫秒位移按当时机体横轴投影累加。“偏航变化”以起转朝向为零。侧视窗口显示当前采样时刻的法向力与自重之比。短暂的接触峰值以 [1 ms 轨迹](results/traces/) 和 [逐圈结果](STATUS.md) 为准。

## 1　原网格六周期

共同初形 H0、纵向候选 HA、横向候选 HB。HA 来自 TS，HB 来自 G1p，都是替补构型。B 在第 3、4 圈机体累计向右 13.22 mm，后两圈向左 1.75 mm，未形成持续横行。三者均有冲击与近零支撑告警。[高清 MP4](animation/six.mp4) · [帧信息](animation/six.json)

![六周期同步运动](animation/six.gif)

## 2　同一 B 构型的网格差异

相同几何、充磁、磁源和时长。第 3 圈结束时，粗网格和原网格的世界 Y 分别为 −3.47、−11.30 mm。第 4 圈末变为 +4.84、−15.67 mm。此图定位分歧发生的时段，不能独立判断根因。[高清 MP4](animation/grid.mp4) · [帧信息](animation/grid.json)

![粗网格与原网格对照](animation/grid.gif)

## 3　直接梯度提案

粗网格 W1、TA、TB 的四周期实际响应。TA 的目标是增强前进，TB 的目标是增加左移。TA 全程前进低于 W1，TB 最终向右。两件均未作为原网格终点。[高清 MP4](animation/update.mp4) · [帧信息](animation/update.json)

![直接梯度提案](animation/update.gif)

## 4　形态更新与改变充磁角

同一粗网格工况。W1 为原形，TS 只改形，Mdiff、Mpair 保持原形而改变两芯磁向。注意 Mpair 前两圈后退以及磁向变化带来的起转位置差异。两组磁向对照未做全局搜索。[高清 MP4](animation/angles.mp4) · [帧信息](animation/angles.json)

![改变充磁角和形态对照](animation/angles.gif)

## 5　磁源距离与抬起

B03，球心在中线上，驱动周期 120 ms。三种工况的深度分别为 76、68、60 mm。60 mm 案例第一步后退，第二步出现大幅运动，存在地面检查、俯仰、失撑及冲击告警，只作失稳诊断。[高清 MP4](animation/depth.mp4) · [帧信息](animation/depth.json)

![三个球心深度下的起步](animation/depth.gif)

## 复现和数据边界

[提取与校验](replay19.py) 从归档节点日志逐帧比对，保留了 [以 5 ms 为间隔的原始整数位移](animation/samples/) 及 [对应输入与日志哈希](animation/samples.json)。每个样本由实际节点位移重建三维有限元网格，核对质量加权质心和 PCB 姿态后，将材料隐式面的顶点按 Q1 单元插值到真实变形位置。[投影渲染](render19.py) 使用三角片深度缓冲显示投影，刚件使用标记点投影的凸包。[同步编码](film19.py) 直接读取逐帧投影和 1 ms 轨迹，未放大形变、未插入人工运动。

MP4 以 20 fps 播放，每帧间隔 5 ms 仿真时间。GIF 以 10 fps 播放，每帧间隔 10 ms，末帧停留 1.6 秒后循环。两者均慢放 10 倍。仅是仿真回放，不是实物视频。

在 [RUN.md](RUN.md) 的 PowerShell 环境中另需 Pillow、imageio-ffmpeg 和微软雅黑字体。已提交的采样文件足够复现，无需重新求解。执行以下命令可重建全部回放。

```powershell
& $py -B replay19.py
& $py -B render19.py
& $py -B film19.py
```

只需一组时可以在渲染脚本后加对应的工况编号，例如 `render19.py H0 HA HB`，在编码脚本后加组名，例如 `film19.py six`。若在独立空输出目录从本机原始 COMSOL 缓存重新提取，使用 `replay19.py --extract`。该选项会拒绝覆盖已有的采样清单。
