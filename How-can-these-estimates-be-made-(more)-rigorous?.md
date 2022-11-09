At present, these estimates rely on two things:

1. Correct and error-free implementation of the Mathematica code.
2. The closed-source internal precision algorithms used by Mathematica for "Reals".

These we refer to as *human error* and *machine error*.

# Human error

The first component, the human error, lies in the encoding of `B` and `tailSum`, which can only be dealt with by Mathematica-literate scrutiny of someone who knows the mathematical construction (also detailed here). This is made easier since the functions used are somewhat simple and can be readily explained, provided one has a grasp of the Mathematica syntax, mainly

* in-built functions around lists and matrices,
* pure functions e.g., `# + 1 &`, and 
* different ways of applying functions (`[]`, `@`, `@@`, `\@`, `@@@` etc.).

# Machine error

The previous is part of the open-source nature of the code (if not the inner workings) and confidence can be built with scrutiny. On the other hand, the closed-source nature of Mathematica is perhaps more of a barrier to confidence, specifically when

1. performing the `Det` operation to large matrices comprising `Real` values (as in `matrixSum`), and  

2. using the `NSum` function to estimate an infinite, polynomially decaying series (as in `tailSum`).

Let us consider these in turn:

## `Det` applied to large matrices.

### Problem

Here, we are concerned both that the errors in the entries in `B` may unpredictably stack up under the `Det` operation, and that the operation itself introduces errors.

### Potential solution

To remedy this, an analogue of interval arithmetic may suffice: we augment the definition of `B` when we encode the value of the entries, by rounding them up to the nearest value of `10^(-n)`, for a given integer `n`:

    upperB[m,δ,n] = SparseMatrix[ {#1,#2} -> Ceiling[ #3^(3δ + λ(1-δ)), 10^(-n) ]  ...

I.e., take the original value, round it up to the nearest multiple of $10^{-n}$, which is automatically stored as a `Rational` number, and encode that as the value at the appropriate index.

### Justification

If $B$ is a matrix of non-negative entries, the function

$$ B \mapsto \sum_{n=1}^\infty g(B^n)$$

is increasing in each individual entry. Hence, rounding non-zero entries up in `B` increases the value of the sum. 

Moreover, Mathematica appears to automatically use infinite precision when evaluating `Det` of a matrix of `Rationals`.


Calling `upperB[2,0.8285,5]` returns the matrix

    {{0, 0, 0, 0}, {46741/100000, 5773/20000, 3893/20000, 0}, {9737/25000, 3239/12500, 2847/12500, 0}, {8217/20000, 6847/20000, 20141/100000,0}}

i.e., in TeX form,

$$ \left(
\begin{array}{cccc}
 0 & 0 & 0 & 0 \\
 \frac{46741}{100000} & \frac{5773}{20000} & \frac{3893}{20000} & 0 \\
 \frac{9737}{25000} & \frac{3239}{12500} & \frac{2847}{12500} & 0 \\
 \frac{8217}{20000} & \frac{6847}{20000} & \frac{20141}{100000} & 0 \\
\end{array}
\right).$$

which, replacing `B[2,0.8285]` with this matrix, `upperB[2,0.8285,5]` in the definition of `matrixSum[m,δ]`, gives a precise rational number

$$f_1(0.8285) \leq \frac{1325284720489}{1521022000000} = 0.871312\ldots \qquad (m=2)$$

whereas `matrixSum[2,0.84]` returns `0.8712781810128404`.





## `NSum` applied to infinite, polynomially decaying series
