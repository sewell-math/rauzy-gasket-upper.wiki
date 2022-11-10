Here, we collate the definitions used in the preprint.

# The criterion of Theorem 6.2

Fix $\lambda = \frac32 - \frac1{\sqrt3} = 0.9226\ldots$. For given $m \in \mathbb N$ and $\delta \in (0,1)$, we define

1. a square matrix $B$ of size $\frac{3^m-1}2$, whose entries are rational numbers raised to the power $3\delta + \lambda(1-\delta)$;

and independently of $m$, the values (for $k \in \mathbb N$)

2. $\displaystyle a_k = \left(\frac {k+1}{2k+1} \right)^{3\delta + \lambda (1-\delta)} + \frac 1 {8^\delta} \left(\frac {k+1}{2k+1} \right)^{\lambda (1-\delta)}$; and

3. $\displaystyle b_k = \left(\frac {k+2}{k+3}\right)^{3\delta + \lambda (1-\delta)}.$

Assuming these definitions, we seek to compute the value $\delta_m$ for which

$$ f_1(\delta_m) f_2(\delta_m) = 1 $$

where, for $B = B(m,\delta)$, $a_k = a_k(\delta)$ and $b_k = b_k(\delta)$ as above, 

$$ f_1(\delta) := \sum_{n=1}^\infty g(B^n) = g[(I-B)^{-1}],$$

where $g(M)$ here denotes taking a particular (off-diagonal) entry in the matrix $M$ (made explicit in the next section), and

$$ f_2(\delta) = \sum_{k=m}^\infty a_k \prod_{j=1}^{m-1} b_j = (m+2)^{3\delta + \lambda(1-\delta)} = \sum_{k=m}^\infty \left(\frac{k+1}{(k+2)(2k+1)}\right)^{3\delta + \lambda(1-\delta)} + 8^{-\delta} \left(\frac{k+1}{2k+1}\right)^{\lambda(1-\delta)}(k+2)^{3\delta + \lambda(1-\delta)}.$$

Since (the definitions of) $f_1$ and $f_2$ are strictly decreasing, it suffices to calculate $f_1(\delta)$ and $f_2(\delta)$ sufficiently accurately to determine the sign of $f_1(\delta)f_2(\delta)-1$.

# The matrix $B$ and the coordinate function $g$.

One can consider the matrix $B$ to be the weighted adjacency matrix of the directed graph $G$,

## Vertices of $G$

whose vertices are given by equivalence classes (denoted here using square brackets) in

$$ V = \frac{\\{1,2,3\\}^{m+1} \setminus \\{1\\}^{m+1}\cup\\{2\\}^{m+1}\cup\\{3\\}^{m+1}}{S^3},$$

where the permutation group $S^3 = \text{Sym}\\{1,2,3\\}$ acts coordinate-wise:

$$ \sigma \cdot (v_1,\ldots, v_{m+1}) = (\sigma(v_1),\ldots, \sigma(v_{m+1})).$$

(This is intended to make use of the $S^3$-symmetries inherent in the Rauzy gasket.)

**Note**: One can show that each orbit is of order 6, and so there are $\frac{3^{m-1}-3}{6} = \frac{3^m-1}{2}$ such classes or vertices.

We choose representatives of this class to be given by tuples of the form $(1,1,\ldots,1,3,v_1,\ldots,v_k)$, i.e., those tuples whose first entry is a 1 and whose the first non-1 entry is a 3. Call this the *standard representative of the class*.

Note that there is one entry where $k=0$, i.e., $i_\text{exit} = (1,1,\ldots,1,3) \in \\{1\\}^m \times \\{3\\}$

## Edges of $G$

Each vertex in $G$ has three outgoing edges (with the exception of that represented by $i_{\text{exit}} \in \\{1\\}^m \times \\{3\\}$, which has none): for $j=1,2,3$, and classes $[i] \neq [i_{\text{exit}}]$ and $[i']$, we write

$$ [i] \mapsto_j [i'] $$

if

- $i = (v_1,\ldots,v_{m+1}) = (1,\ldots,1,3,\ldots)$ is the standard representative of $[i]$ (assumed WLOG), and
- $[i'] = [(j,v_1,\ldots,v_m)]$.

Thereby, we define that the edge $([i],[i'])$, i.e., from $[i]\neq[i_{\text{exit}}]$ to $[i']$, exists if and only if $[i] \mapsto_j [i']$. 

## Edge weights of $G$

If $[i] \mapsto_j [i']$ and $i = (v_1,\ldots,v_{m+1})$ is in standard representative of $[i]$, then we assign the weight of the edge $([i],[i'])$ to equal

$$ w_j(i) = \max_{x \in \Delta_i} \left((2-x_j)^{-3\delta + \lambda(1-\delta)} \right)$$

where $\Delta_i$ is the triangle whose vertices are given by the columns of the matrix product

$$M_{v_1}M_{v_2}\cdots M_{v_{m+1}},$$

normalised to have $l^1$ norm equal to 1 (i.e., divide each column by its total to get the vertex). 

where the matrices are given by

$$ M_1 = \left(
\begin{array}{ccc}
 1 & 1 & 1 \\
 0 & 1 & 0 \\
 0 & 0 & 1 \\
\end{array}
\right),
\qquad
M_2 = \left(
\begin{array}{ccc}
 1 & 0 & 0 \\
 1 & 1 & 1 \\
 0 & 0 & 1 \\
\end{array}
\right),
\qquad
M_3 = \left(
\begin{array}{ccc}
 1 & 0 & 0 \\
 0 & 1 & 0 \\
 1 & 1 & 1 \\
\end{array}
\right).
$$

## Definition of $B$ as a function $V\times V \to [0,1)$

Altogether, this encodes the matrix $B$ as a function $V\times V \to [0,1)$, where $B([i],[i'])$ equals the weight above if the edge $([i],[i'])$ exists in $G$, and zero otherwise.

Matrix multiplication is defined canonically without numerical indexing: i.e., for $C,D:V\times V \to \mathbb R$, the matrix product $C\cdot D$ is given  by

$$ (C\cdot D)([i],[i']) = \sum_{[j]\in V} C([i],[j]) D([j],[i']).$$

In any case, one has that the $([i],[i'])$th entry of the $n$th power of $B$, $B^n$, is the sum over all edge paths of length $n$ in $G$ from $[i]$ to $[i']$, of the product of the edge weights of the $n$ comprising edges, and therefore the sum

$$ \sum_{k=1}^\infty B^n([i],[i']) = \left(\sum_{k=1}^\infty B^n\right)([i],[i'])$$

as the corresponding sum over edge paths of any length from $[i]$ to $[i']$.

One such component is of interest, namely the $([i_\text{entry}],[i_\text{exit}])$ entry, where

- $i_\text{entry} = (1,3,...,3) \in \\{1\\}\times\\{3\\}^m$, and
- $i_\text{exit}  = (1,...,1,3) \in \\{1\\}^m \times \\{3\\}$.

and for a matrix $M: V \times V \to \mathbb R$, we define $g(M)$ to be this entry, i.e., $M([i_\text{entry}],[i_\text{exit}])$.

On the next page, we describe the enumeration $V \to \\{1,2,...,\frac{3^m-1}2\\}$ which we use to define $B$ as an honest-to-god indexed matrix. In particular, we will have the convenient correspondences $[i_\text{exit}] \leftrightarrow 1$ and $[i_\text{entry}] \leftrightarrow \frac{3^m-1}2$.