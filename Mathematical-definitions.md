Here, we collate the definitions used in the preprint.

# The criterion of Theorem 6.2

Fix $\lambda = \frac32 - \frac1{\sqrt3} = 0.9226\ldots$. For given $m \in \mathbb N$ and $\delta \in (0,1)$, we define

1. a square matrix $B$ of size $\frac{3^m-1}2$, whose entries are rational numbers raised to the power $3\delta + \lambda(1-\delta)$;

and independently of $m$, the values ($k \in \mathbb N$)

2. $\displaystyle a_k = \left(\frac {k+1}{2k+1} \right)^{3\delta + \lambda (1-\delta)} + \frac 1 {8^\delta} \left(\frac {k+1}{2k+1} \right)^{\lambda (1-\delta)}$; and

3. $\displaystyle b_k = \left(\frac {k+2}{k+3}\right)^{3\delta + \lambda (1-\delta)}.$

Assuming these definitions, we seek to compute the value $\delta_m$ for which

$$ f_1(\delta_m) f_2(\delta_m) = 1 $$

where, for $B = B(m,\delta)$, $a_k = a_k(\delta)$ and $b_k = b_k(\delta)$ as above, 

$$ f_1(\delta) := \sum_{n=1}^\infty g(B^n) = g[(I-B)^{-1}],$$

where $g(M)$ here denotes taking a particular (off-diagonal) entry in the matrix $M$ (made explicit in the next section), and

$$ f_2(\delta) = \sum_{k=m}^\infty a_k \prod_{j=1}^{m-1} b_j.$$

Since (the definitions of) $f_1$ and $f_2$ are strictly decreasing, it suffices to calculate $f_1(\delta)$ and $f_2(\delta)$ sufficiently accurately to determine the sign of $f_1(\delta)f_2(\delta)-1$.

# The matrix $B$ and the coordinate function $g$.

One can consider the matrix $B$ to be the weighted adjacency matrix of the directed graph $G$, whose vertices are given by equivalence classes 

$$ \frac{(\{1,2,3\})^{m+1} \setminus \{1\}^m\cup\{2\}^m\cup\{3\}^m}{S^3},$$

where the action of $S^3 = \text{Sym}\{1,2,3\}$ here is the coordinate-wise application:

$$ \sigma \cdot (i_1,\ldots, i_{m+1}) = (\sigma(i_1),\ldots, \sigma(i_{m+1}))$$

