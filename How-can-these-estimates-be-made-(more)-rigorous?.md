At present, these estimates rely on the reduction/elimination of two forms of error:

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

Let us consider these in turn. We now suggest some strategies for the skeptical reader to build their confidence in the results (while sticking with Mathematica):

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

Moreover, Mathematica appears to automatically use exact precision when evaluating `Det` of a matrix of `Rationals`.


For example, calling `upperB[2,0.8285,5]` returns the matrix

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

and Mathematica shows no limit to the size of Rationals it can handle. For example, `upperMatrixSum[5,0.7635,5]` returns a rational number with 569 digits in both the numerator and denominator, namely

$$\frac{17145892120860589261635639908056313983076902105553620972597746904290321769877432692463442642886712521123131667572759741375517917886747260619513718394628908957857629403597532658958795376102079861298796825581345197857096600165587612341101303943220514488319495478602346141482536506399521367228308153791944486164127272544121824456477963939373025491268809313503297491619722138379122105189617499091975525522258138102994869834377835337991410567967787601730394401457974926169758358627205730632581039881365991334968366547317423774173782522691374469033291716516157560244587032193}{33629804419934341280600600594202491197652734576218580136845049232634076157600152818033994228275254968804414914550752951302373835475406102561398201701925955286304024375862624321330157566879694287483436962469200465232906118068297068499731643138499032491810049632281120472363157319256445786637062909250475334786333348146929975252165452174060466766502493949218778912162140749467551665904932179397517738633103083011504619010974553125461394726612029588856877310546052315609453401617705138008454265468958517827851812745717359230358842550458293505210446890515625000000000000000}$$

which equals $0.509842\ldots$. Thus, there is reason to believe the figure to be exact.

### Limitations

So although this helps to validate our estimates rigorously; this is at the obvious expense of computing demands (memory and processing power).

Fortunately, on the author's aging laptop, this approach appears to work (and validate our estimates) for $m \leq 7$, i.e., to verify all but the last two estimates. $n=5$ appears to suffice in all cases.

## `NSum` applied to infinite, polynomially decaying series

The second process is a little simpler to deal with. Assuming it has been codified correctly, we ask Mathematica to calculate the sum $f_2(\delta)$ using the `NSum` function, which uses some form of sequence acceleration after computing a certain number of terms (15 by default, but changing this value to 200 affected changes only on the order of $10^{-10}$). The values were not significantly affected by changing

Rigorously speaking, since the terms are decreasing, one could use a naive integral bound for the remainder of the series, or simply truncate the sum in case of lower bounds. However, perhaps because the terms are polynomially decaying, we found we could not improve upon the accuracy of `NSum` in this case, and the error appears certainly much less than what we require for the estimates given elsewhere (the order of $\pm 1\%$ for each factor).





