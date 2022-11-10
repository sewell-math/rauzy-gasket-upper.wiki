# Introduction

The Wolfram Mathematica code in this repository was written to check the assumption of Theorem 6.2 (§6, p.9) in the following preprint of M. Pollicott and B. Sewell:

[An Upper Bound on the dimension of the Rauzy gasket](https://arxiv.org/abs/2110.07264).

More specifically, for each fixed $m = 1,2,\ldots, 9$, the code is used to estimate $\delta_m$, the infimal values for which this assumption is satisfied.

The intention here, to partly countenance the closed-source nature of Mathematica, is to reduce the chance or effect of human/computer errors by making the code behind the estimates as transparent and verifiable as possible. Some basic knowledge of Mathematica syntax and functions is necessary to understand the functions but hopefully the mathematical background is also clear and can be encoded in different languages.

# Wiki contents 

This wiki has four pages besides this one:

1. The mathematical definitions/criterion we wish to encode/check.
2. The Mathematica functions we define.
3. The values we get (assuming all is well).
4. Ideas to make these estimates "more rigorous".

# What you could do (if you are so inclined)

The ways you can contribute to this code should be quite clear, but we list them for completeness. We welcome any efforts in this direction.

Mathematica-literate readers can

1. scrutinise/examine the code,
2. run the code on a more powerful computer to find δₘ for larger m (at least 10), or
3. apply a rigorised form of the code (as explained on page 4) to confirm the estimates given on page 3.

Others still can

1. find errors in this wiki (or the preprint itself!); or
2. translate this code into a resource efficient or open source programming language.

Thank you for your kind attention!