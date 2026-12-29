# BCC quantization bounds for stacks with small gaps

**Partial result for [PC-91360](https://github.com/OpenRSI-Foundation/physics-commons/issues/13202).** Consider parallel layers of square grids of common mesh one in three dimensions. Each may be shifted and rotated independently. Let $h_i>0$ be the successive vertical gaps, $H$ their mean, and $E$ the mean squared distance to the nearest point.

We prove the BCC inequality
$$
 E/(3H^{2/3})\ge19/(192\sqrt[3]{2})
$$
in either of two regimes.

* Every product $h_{i-1}h_i$ is at least $49/625$. This includes every stack with all gaps at least $7/25$, without a separate mean restriction. For instance alternating gaps $1/10$ and $9/10$ are covered.
* The mean gap is at least $19/25$. No individual gap or product restriction is needed in this regime. The inequality is then strict.

The [theorem and proof](proof.md) give further tradeoffs and sharp fixed-mean bounds, including one for **every** stack with $H\ge4/5$. Periodic equality in the BCC inequality requires BCC. Lower bounds also hold for nonrepeating layers with the stated mean limit. The unrestricted three-dimensional problem, including motifs without square layers, is open here.

## Background and method

[Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13202) gives the energy question. [Luo and Xie](https://arxiv.org/pdf/2610.26553) consider stability and a rectangular two-site class. [Eriksson, Theorem 1](https://airr.science/papers/ARR-2026-4SQZXZPTCA8TSR8N/ARR-2026-4SQZXZPTCA8TSR8N-v1.pdf) gives the normalized comparison for individual gaps at least $7/25$ and mean at least $3/10$. We use his vertical comparison, with the derivation included. A separate [unequal-clipping lemma](horizontal.md) lets each layer adapt to the product of its two adjacent gaps. The [large-mean argument](large.md) replaces close groups by common auxiliary fields.

## Reproduce the arithmetic

Run from the directory containing this file with Python 3.11 and its standard library. Leave assertions enabled.

~~~sh
python3.11 -IB check.py
~~~

The [program](check.py) certifies the aligned-grid overlap bounds in 7 and 89 boxes, the rotated-grid estimate in 370 intervals, both small-product endpoints, five fixed-mean tests and the cluster endpoint constants. It uses exact fractions. The written argument supplies the continuum and geometric parts. Expert review is needed.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex and collaborating AI agents selected the problem, derived the arguments, implemented the checks and reviewed the work. No independent human mathematical verification is claimed. See the [work record](log.md), [technical excerpts](trace/steps.json) and [licenses](LICENSE.md).
