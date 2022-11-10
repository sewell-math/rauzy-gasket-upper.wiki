Applying the Mathematica code in this repository, we obtain the following values of $\delta_m$, rounded up to four decimal places. further values are possible, but beyond the capabilities of the author's laptop.

The first two columns are exact, found applying Newton's algorithm ad hoc. The rest of the entries show the computations, here rounded appropriately which together show (assuming the validity and accuracy of the code) that these values are correct.

It also demonstrates the accuracy required in the end product is typically of the order of $10^{-4}$.

| m | δₘ | `tailSum[m,δₘ]` | `matrixSum[m,δₘ]` | `tailSum[m,δₘ] matrixSum[m,δₘ]` |  `tailSum[m,δₘ-0.0001]` | `matrixSum[m,δₘ-0.0001]` | `tailSum[m,δₘ-0.0001] matrixSum[m,δₘ--0.0001]` |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 1 | 0.8512 | 0.999805 | 1 | 0.999805 | 1.000002 | 1 | 1.000002 | 
| 2 | 0.8285 | 1.14735 | 0.871278 | 0.99966 | 1.14761 | 0.87143 | 1.00006 | 
| 3 | 0.7982 | 1.40332 | 0.712354 | 0.99966 | 1.40366 | 0.712636 | 1.0003 |
| 4 | 0.7771 | 1.68096 | 0.594877 | 0.999965 | 1.68138 | 0.595263 | 1.00087 |
| 5 | 0.7635 | 1.95974 | 0.509753 | 0.998981 | 1.96024 | 0.510225 | 1.00017 |
| 6 | 0.7545 | 2.23597 | 0.446935 | 0.999335 | 2.23656 | 0.447485 | 1.00083 |
| 7 | 0.7465 | 2.50811 | 0.398422 | 0.999285 | 2.50878 | 0.399042 | 1.00111 |
| 8 | 0.7444 | 2.77659 | 0.359787 | 0.998981 |  2.77734 | 0.360473 | 1.00116 |
| 9 | 0.7415 | 3.04236 | 0.328463 |  0.9993 |  3.04318 |  0.329212 |  1.00185 |
