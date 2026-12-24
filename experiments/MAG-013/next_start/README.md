# 以实际材料场重启

推荐 3163_019_A 和 3163_037_local。每件都有 material.npz、manifest.json、physics.json 和独立进程生成的 proof.json。实际外壳与两个芯的材料场按该顺序存放，哈希覆盖小端、连续、64 位浮点数组。

从实验目录核对并创建网格。

~~~powershell
python restart.py --inspect 3163_019_A
python restart.py --inspect 3163_037_local
python -c "from restart import initialize; m=initialize('3163_019_A'); print(m.info())"
~~~

后续从静止起算，保存全精度状态后再重求 D、侧倾、横漂及弱载梯度。核对哈希无需重新求解。父子关系和硬几何验收见各件清单。rule.json 为已验证状态，hypothesis.json 为看目标导数前的冻结记录。

[判定和假设](../HYPOTHESES.md) · [复算与恢复](../RUN.md)
