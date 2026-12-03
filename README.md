# Moment theory approach to Gaussian quadratures with prescribed nodes

**Rajkamal Nailwal and Aljaž Zalar**  
[Manuscript (PDF)](https://zalara.github.io/Papers/GQR.pdf) · [arXiv:2412.20849](https://arxiv.org/abs/2412.20849)

These Mathematica notebooks reproduce Examples 3.6 and 3.7. Both ask whether a positive six-node quadrature rule can match the moments $\gamma_k=k!$ for $k=0,\ldots,9$ when two nodes are prescribed. Changing just one prescribed node changes the answer.

| Example | Prescribed nodes | Result | Files |
| --- | --- | --- | --- |
| [3.6, pp. 11–13](https://zalara.github.io/Papers/GQR.pdf#page=11) | $1/3$ and $11$ | No such rule exists, even if one node may be at infinity. | [Notebook](Example_3-6.nb) · [PDF](Example_3-6.pdf) |
| [3.7, p. 13](https://zalara.github.io/Papers/GQR.pdf#page=13) | $1$ and $11$ | A rule exists with six distinct real nodes and positive weights. | [Notebook](Example_3-7.nb) · [PDF](Example_3-7.pdf) |

## Running the examples

The PDFs show the inputs and saved outputs. To rerun the calculations, download an individual `.nb` file or extract the [repository ZIP](https://github.com/ZalarA/Quadratures/archive/refs/heads/main.zip). Open the notebook in Wolfram Mathematica and evaluate the cells in order with **Shift+Enter**. Both notebooks were created with Mathematica 14.0 and generate their own moment data.

Start each notebook with a fresh kernel. In Example 3.6, the calculation for a node at infinity reuses `locMom` from the first part.

## How the tests work

For prescribed nodes $x_1,x_2$, set $f(x)=(x-x_1)(x-x_2)$. Both notebooks use the localizing matrix $H_f(3)$ to construct a monic quartic $g$ whose roots are the four candidate nodes. The product $h=fg$ determines the next moment $\gamma_{10}$ and hence the extended moment matrix $M_5$, called `DegreeFive` in the code.

[Theorem 3.1](https://zalara.github.io/Papers/GQR.pdf#page=5) requires $H_f(3)$ to be invertible and $M_5$ to be positive definite. The localizing matrix is invertible in both examples. After evaluating either notebook, run

```wolfram
{Det[locMatrix], DegreeFive[[-1, -1]], PositiveDefiniteMatrixQ[DegreeFive]}
```

| Example | $\det H_f(3)$ | Candidate $\gamma_{10}$ | $M_5$ positive definite? |
| --- | ---: | ---: | --- |
| 3.6 | $-2200048/9$ | $492324551232/137503$ | `False` |
| 3.7 | $230544$ | $5944515264/1601$ | `True` |

Example 3.6 also applies [Theorem 3.2](https://zalara.github.io/Papers/GQR.pdf#page=6). A node at infinity can change only the degree-nine moment. The five finite nodes would have to reproduce $\gamma_8=40320$, but the recurrence gives $73385484/1861$. This rules out the generalized quadrature as well.

## Recovering the weights in Example 3.7

The notebook computes the nodes. The following optional step uses its polynomial `h` to recover the weights from the first six moments and then checks all ten moment equations.

```wolfram
nodes = Sort[x /. NSolve[h[x] == 0, x, Reals, WorkingPrecision -> 60]];
vand = Table[nodes[[j]]^k, {k, 0, 5}, {j, 1, 6}];
weights = LinearSolve[vand, Table[k!, {k, 0, 5}]];
errors = Table[weights . (nodes^k) - k!, {k, 0, 9}];

N[Transpose[{nodes, weights}], 12] // TableForm
{Min[weights] > 0, Max[Abs[errors]] < 10^-30}
```

The final check should return `{True, True}`. The largest node, approximately $50.96738549$, has weight about $2.24\times10^{-12}$. Keep the full precision of the roots when solving for the weights.
