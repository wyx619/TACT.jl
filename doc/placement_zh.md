# 物种放置与可复现性

[English](placement.md) · [目录](README_zh.md) · [快速入门](quickstart_zh.md)

## 速率估计

`run_precalcs(taxonomy, backbone; min_ccp=0.8, yule=false, cores=Threads.nthreads())` 返回 `Rates`，每个有名称的分类阶元对应一个 `Rate`。信息充分时估计出生率和死亡率；信息不足或树冠捕获概率过低的阶元可继承速率，来源记录在 `source` 中。`yule=true` 使用纯出生模型。预计算和放置应使用相同的 `min_ccp`。

## 生成重复

```julia
rates = run_precalcs(tax, bb; min_ccp=0.8, cores=6)
trees, reports = make_replicates(bb, tax, rates, 0.8, 42, 100; cores=6)
tree, report = make_replicate(bb, tax, rates, 0.8, 42)
```

每次重复使用骨干树的独立副本。`make_replicates` 通过 `replicate_seed` 为每个编号派生种子；第一棵树并非直接使用输入种子，因此不一定与单独调用的 `make_replicate` 一致。输入、种子和包版本相同时，结果与工作线程数及调度顺序无关。Python TACT 的随机数生成器和优化器不同，相同种子不意味着树相同。

通过 `-t 6` 启动 Julia 才能使用六个 Julia 线程。`cores` 限制并发工作数，默认值为 `Threads.nthreads()`，不能创建额外线程。速率预计算和结果检查也支持 `cores`。库不修改全局 BLAS 设置。`make_replicates` 将所有树和报告保存在内存中返回，重复数很大时应考虑内存占用。
