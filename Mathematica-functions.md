Here, we detail the Mathematica functions we use to codify the matrix $B$ and evaluate $f_1(\delta)$ and $f_2(\delta)$.

# The matrix $B$

Most work goes into defining the matrix B, as a SparseMatrix object

`B[m_,δ_] := SparseMatrix[ ... ]`

where the main argument is a list (i.e., a sequence of elements separated by commas and closed in braces), whose elements are assignments of the form

`{index_1,index_2} → weight`,

and the secondary argument fixes the size.

## Enumeration of the vertex set $V$

We represent and enumerate $V$ as follows:

For a given class $[i] \in V$ with $i = (1,\ldots,1,3,x_1,\ldots,x_k)$, the standard representative (where $k \in \{0,1,\ldots,m-1\}$), we identify it with the length $k$ list

`{x_1,x_2,\ldots,x_k}`,

which, in the case of $i = i_\text{exit}$, is the empty list `{}`. 

### `nodes[m]`

We define `nodes[m]` to give for $k$ between 1 and m-1:

`nodes[m_Integer] := nodes[m] = Join@@Table[Tuples[{1,2,3},j],{j,1, m-1}]`

E.g., `nodes[3]` returns

`{{1},{2},{3},{1,1},{1,2},{1,3},{2,1},{2,2},{2,3},{3,1},{3,2},{3,3}}`

Note that this misses out `{}`, corresponding to $[i_\text{exit}]$

### Enumeration via `FromDigits`

This in turn gives a convenient enumeration:

$$[i] \mapsto (x_1,x_2,\ldots,x_k) \mapsto 1 + \sum_{j=1}^k 3^{k-j} x_k $$

with $[i_\text{exit}]$ assigned to 1.

One can prove inductively, or just for the small values of `m` concerned, that this gives a bijection from $V$ to the integers between $1$ and $\frac{3^m-1}2$. 

Conveniently, it also assigns $[i_\text{exit}]$ to the index 1 and $[i_\text{entry}]$ to the index -1.

Moreover, on the elements of `nodes[m]`, it can be easily executed using the function `FromDigits[#,3]&`, and gives a precise ordering of `nodes[m]`, as can be verified for individual `m` by calling

`FromDigits[#,3]&/@ nodes[m] + 1 == Range[(3^m-1)/2]`.

### `outgoingIndices`

Input: the parameter `m` and a list `shortlist` of length between `1` and `m-1` (i.e., an element of `nodes[m]`).

Output: `{index_1,index_2,index_3}`, where `index_j` is the index (i.e. a number) of the class $[j,i_1,\ldots,i_m]$, where $(i_1,\ldots,i_{m+1})$ is the standard representative of the class represented by `list`.

    outgoingIndices[m_Integer,list_]:=
        1 + FromDigits[#,3]&/@
	{
		Most[#],
		Join[ Table[3,m-Length[#]-1], {2}, Most[#]/.{1->3,2->1,3->2}],
		Join[ Table[3,m-Length[#]-1], {1}, Most[#]/.{1->3,3->1}     ]
	}&[list]

###  The matrices `m1`, `m2` and `m3`, and 

We simply encode `m1`, `m2`, `m3` and `M1[n]` as the matrices $M_1$, $M_2$, $M_3$ and $M_1^n$ respectively (in the syntax of Mathematica, as a list of lists, where the inner lists are considered rows):

    m1 = {{1,1,1},{0,1,0},{0,0,1}};
    m2 = {{1,0,0},{1,1,1},{0,0,1}};
    m3 = {{1,0,0},{0,1,0},{1,1,1}};
    
    M1[n_Integer] := M1[n] = {{1,n,n},{0,1,0},{0,0,1}};

### `maxima`

Input: the parameter `m` and a list `shortlist` of length between `1` and `m-1` (i.e., an element of `nodes[m]`).

Output: `{max_1,max_2,max_3}`, where `max_j` is 

$$ \max_{x \in \Delta_i} (2-x_j)^{-1} = (2-\max_{x \in \Delta_i}(x_j))^{-1},$$

where $i$ is the standard representative of the class represented by `list`.

    maxima[m_Integer,list_] := 
        Max/@
            Transpose[
                #/({1,1,1}.#)&/@
                Transpose[
                     M1[m-Length[shortlist]].m3.Fold[#1.Switch[#2, 1,m1, 2,m2, 3,m3]&,IdentityMatrix[3],list]
                ]
            ]
        // (2-#)^(-1)&

### `B`

`B` takes 

    λ = 3/2-1/Sqrt[3];
    B[m_,δ_] := SparseArray[{#1+1,#2+1}->#3^(3δ+λ(1-δ))&@@@Transpose@{Table[FromDigits[#,3],3],outgoingIndex[m,#],maxima[m,#]}&/@nodes[m]//Flatten,{(3^m-1)/2,(3^m-1)/2}]

# The matrix sum f_1(δ) — `matrixSum[m,δ]`

    matrixSum[1,δ] = 1;
    
    matrixSum[m_Integer,δ_] :=
         (-1)^((3^m+1)/2)
         Det@Most@Transpose@Rest[#]/Det[#]
         &[IdentityMatrix[(3^m-1)/2]-Normal@B[m,δ]]

Here we use

$$\sum_{k=0}^\infty B^n = (I-B)^{-1}$$

to calculate

$$ \sum_{k=1}^\infty g(B^n) = g[(I-B)^{-1}] $$

(assuming the series converges), which we then express as the ratio of two determinants: the $(1,\frac{3^m-1}2)$st minor of (I-B), divided by the determinant of $I-B$.

# The polynomial sum f_2(δ) — `tailSum[m,δ]`

