# Minimum output Rényi entropies of fermionic product channels

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

We determine the regularized minimum output Rényi entropies of fermionic product channels at every integer order from two onward and at infinity. Two physical uses attain the limit.



## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run [checks.py](checks.py) with Python and NumPy. The [scope of the numerical tests](VERIFICATION.md) and the [output](checks.txt) distinguish finite consistency checks from the analytic proofs.

## Problem and version links

[Bravyi, Proposition 1](https://arxiv.org/abs/quant-ph/0507282) · [Salek et al., Section IV](https://arxiv.org/abs/2610.06758) · [Paper page](https://ghoulrabbit.github.io/fermionic-output-entropies/) · [Version 1.0](https://github.com/GhoulRabbit/fermionic-output-entropies/tree/v1.0) · [Citation](CITATION.cff)

What is the minimum output entropy per use when fermionic product channels are composed using the canonical anticommutation relations? Theorem 1.1 determines the regularized minimum and every even block length at integer orders at least two and at infinity. Physical inputs improve strictly at two uses exactly when an attenuation has odd multiplicity. At order one Theorem 5.1 gives the corresponding result on the stabilizer convex hull. The general von Neumann entropy problem remains open.

费米乘积信道按正则反对易关系多次使用，每次的最小输出熵是多少？对所有不低于二的整数阶和无穷阶，定理 1.1 给出正则化值与每个偶数次使用的精确值。限制为物理输入时，两次使用严格改善单次表现，当且仅当某个衰减值的重数为奇数。定理 5.1 证明了一阶在稳定子凸包上的对应结果。

Zirun Nie. Minimum output Rényi entropies of fermionic product channels. Preprint, version 1.0, 27 December 2026. https://github.com/GhoulRabbit/fermionic-output-entropies/tree/v1.0
