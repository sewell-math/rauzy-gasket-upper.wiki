Here, we detail the Mathematica functions we use to codify the matrix $B$ and evaluate $f_1(\delta)$ and $f_2(\delta)$.

# The matrix $B$

## Overview

Most work goes into defining the matrix B, as a `SparseMatrix` object

`B[m_,δ_] := SparseMatrix[arg_1,{(3^m-1)/2,(3^m-1)/2}]`

where `arg_1` is a list whose elements are assignments of the form

`{index_1,index_2} → weight`

i.e., encoding that the `index_1,index_2`'th entry of `B` has value `weight`.

(the second argument fixes the size.)

## Enumeration of the vertex/index set $V$

We represent and enumerate $V$ as follows:

For a given class $[i] \in V$ with $i = (1,\ldots,1,3,v_1,\ldots,v_k)$, the standard representative (where $k \in \{0,1,\ldots,m-1\}$), we identify it with the length $k$ list

`{v_1,v_2, ... ,v_k}`,

which, in the case of $i = i_\text{exit}$, is the empty list `{}`. 

### `nodes[m]`

A simple code giving a listing representatives of elements in $V$, except the class $[i_\text{exit}]$

**Input:** 

A positive integer `m`.

**Output:**

A list consisting of all tuples of size $k: 1\leq k \leq m-1$ in 1s, 2s and 3s, representing all classes/vertices _except_ $[i_\text{exit}]$ in $V$:

e.g., `nodes[3]` returns

`{{1},{2},{3},{1,1},{1,2},{1,3},{2,1},{2,2},{2,3},{3,1},{3,2},{3,3}}`

**Code:**

`nodes[m_Integer] := nodes[m] = Join@@Table[Tuples[{1,2,3},j],{j,1,m-1}]`

### Enumeration of `nodes[m]` via `FromDigits`

This in turn gives a convenient enumeration of $V$:

$$[i] \mapsto (v_1,v_2,\ldots,v_k) \mapsto 1 + \sum_{j=1}^k 3^{k-j} v_k $$

with $[i_\text{exit}]$ assigned to 1.

One can prove inductively, or show merely for the small values of `m` concerned, that this gives a bijection from $V$ to the integers between $1$ and $\frac{3^m-1}2$.

Conveniently, it also assigns $[i_\text{exit}]$ to the index 1 and $[i_\text{entry}]$ to the index -1.

Moreover, on the elements of `nodes[m]`, it can be easily executed using the function `FromDigits[#,3]&`, and gives a precise ordering of `nodes[m]`, as can be verified for individual `m` by calling

`FromDigits[#,3]&/@ nodes[m] + 1 == Range[(3^m-1)/2]`.

### `outgoingIndices`

This is the code that takes a tuple representing some $[i] \in V$ and returns the three indices $[i']$ for which $[i] \mapsto_j [i']$, i.e., so that the entry $B([i],[i']) \neq 0$.

**Input:** 

Integer `m` and a list `list` of length between `1` and `m-1` whose elements are 1s, 2s and 3s (i.e., an element of `nodes[m]`).

**Output:** 

List `{index_1,index_2,index_3}`, where `index_j` is the index (calculated using `1 + FromDigits`) of the class $[j,i_1,\ldots,i_m]$, where $(i_1,\ldots,i_{m+1})$ is the standard representative of the class represented by `list`, which is obtained by prepending $(1,...,1,3)\in\\{1\\}^{m-k}\times\\{3\\}$.

That is, we take a $k$-tuple `{v_1,...,v_k}`, we prepend `{1,...,1,3}` to make `{1,...,1,3,v_1,...,v_k}`, an $(m+1)$-tuple, and then we put `j,1,...,1,3,v_1,...,v_{k-1}}` into standard form, and shorten it, before calculating its index.

e.g., `outgoingIndices[3,{1,2}]` returns `{2, 10, 7}`.

**Code:**

    outgoingIndices[m_Integer,list_]:=
        1 + FromDigits[#,3]&/@
	{
		Most[#],
		Join[ Table[3,m-Length[#]-1], {2}, Most[#]/.{1->3,2->1,3->2}],
		Join[ Table[3,m-Length[#]-1], {1}, Most[#]/.{1->3,3->1}     ]
	}&[list]

###  The matrices `m1`, `m2` and `m3`

We simply encode `m1`, `m2`, `m3` and `M1[n]` as the matrices $M_1$, $M_2$, $M_3$ and $M_1^n$ respectively (in the syntax of Mathematica, as a list of lists, where the inner lists are considered rows):

    m1 = {{1,1,1},{0,1,0},{0,0,1}};
    m2 = {{1,0,0},{1,1,1},{0,0,1}};
    m3 = {{1,0,0},{0,1,0},{1,1,1}};
    
    M1[n_] := M1[n] = {{1,n,n},{0,1,0},{0,0,1}};

### `maxima`

Using the code for the matrices above, this function calculates the values/weights to be associated to the edges, without the power $3\delta + (1-\delta)\lambda$.

**Input:** 

The integer `m` and a list `shortlist` of length between `1` and `m-1` (i.e., an element of `nodes[m]`).

**Output:**

`{max_1,max_2,max_3}`, where `max_j` is the value associated to the edge $([i],[i'])$ where $[i] \mapsto_j [i']$:

$$ \max_{x \in \Delta_i} (2-x_j)^{-1} = (2-\max_{x \in \Delta_i}(x_j))^{-1},$$

where $i$ is the standard representative of the class represented by `list`.

    maxima[m_Integer,v_] := 
        Max/@
            Transpose[
                #/({1,1,1}.#)&/@
                Transpose[
                     M1[m-Length[v]].m3.Fold[#1.Switch[#2, 1,m1, 2,m2, 3,m3]&,IdentityMatrix[3],v]
                ]
            ]
        // (2-#)^(-1)&

### `B`

Here, we code the matrix $B$.

**Input:**

`m` and `δ` as before

**Output:**

The matrix `B` as a `SparseMatrix` object.

- First, we apply the function `{Table[FromDigits[#,3],3],outgoingIndex[m,#],maxima[m,#]}&` element-wise to `nodes[m]`.

E.g., `{Table[1+FromDigits[#, 3], 3], outgoingIndices[2, #], maxima[2, #]} &` applied to `{1}` returns

`{{2, 2, 2}, {1, 3, 2}, {3/4, 7/13, 5/8}}`

- Second, applying `Transpose` to this list (or matrix) this produces a length list whose elements are of the form `{index_1,index_2,value}`, e.g.,

`{{2, 1, 3/4}, {2, 3, 7/13}, {2, 2, 5/8}}`

in the previous example. The jth element of this latest list comprises 

1. the index of $[i]$ (here 2), 
2. the index of $[i']$ where $[i]\mapsto_j[i']$ (1,3 and 2 respectively), and 
3. the value (sans exponent) to be assigned to the $([i],[i']])$-component of $B$ (3/4,7/13 and 5/8 respectively).

- Third, each of these innermost entries are transformed into an _association_ using the function `{#1,#2}->#3^(3δ+λ(1-δ))&`. E.g., in the previous example, this returns the list

    { {2, 1} ->  (3/4)^((3/2 - 1/Sqrt[3]) (1 - δ) + 3δ),
      {2, 3} -> (7/13)^((3/2 - 1/Sqrt[3]) (1 - δ) + 3δ),
      {2, 2} ->  (5/8)^((3/2 - 1/Sqrt[3]) (1 - δ) + 3 δ)
    }

-Finally, post-applying `Flatten` removes all of the external braces surrounding each association, giving the main argument of `SparseArray`.

**Code:**

    λ = 3/2-1/Sqrt[3];
    B[m_,δ_] := SparseArray[{#1,#2}->#3^(3δ+λ(1-δ))&@@@Transpose@{Table[1+FromDigits[#,3],3],outgoingIndex[m,#],maxima[m,#]}&/@nodes[m]//Flatten,{(3^m-1)/2,(3^m-1)/2}]

# The matrix sum $f_1(δ)$ — `matrixSum[m,δ]`

Having defined `B`, we use

$$\sum_{k=0}^\infty B^n = (I-B)^{-1}$$

to calculate

$$ f_1(\delta) = \sum_{k=1}^\infty g(B^n) = g[(I-B)^{-1}] $$

(this assumes the series converges, but the RHS evaluates to negative otherwise), which we then express as the ratio of two determinants: the $(1,\frac{3^m-1}2)$st minor of (I-B), divided by the determinant of $I-B$.

**Input:**

Integer `m` and Real `δ`, as before.

**Output:**

The value of $f_1(δ)$, using the function `B`:

To the matrix $I - B$, we calculate the ratio 
- whose numerator, `Det@Most@Transpose@Rest[#]/Det[#]` gives the determinant of the matrix minus its last column and first row, and 
- whose denominator, `Det[#]` calculates the straight determinant; 
and multiply by the factor $(-1)^{\frac12(3^m+1)}$, to give the required element of the inverse.

**Code:**

    matrixSum[1,δ] = 1;
    
    matrixSum[m_Integer,δ_] :=
         (-1)^((3^m+1)/2)
         Det@Most@Transpose@Rest[#]/Det[#]
         &[IdentityMatrix[(3^m-1)/2]-Normal@B[m,δ]]



# The sum f_2(δ) — `tailSum[m,δ]`

Here, we simply calculate, from the same inputs, the factor 

$$ f_2(\delta) = \sum_{k=m}^\infty a_k \prod_{j=1}^{m-1} b_j = (m+2)^{3\delta + \lambda(1-\delta)} = \sum_{k=m}^\infty \left(\frac{k+1}{(k+2)(2k+1)}\right)^{3\delta + \lambda(1-\delta)} + 8^{-\delta} \left(\frac{k+1}{2k+1}\right)^\lambda(1-\delta)}(k+2)^{3\delta + \lambda(1-\delta)}}.$$

using `NSum` to estimate the value.

**Code**

    tailSum[m_,δ_]:=(m+2)^(3δ+λ(1-δ)) NSum[((k+1)/((k+2)(2k+1)))^(3δ+λ(1-δ))+2^(-3δ) ((k+1)/(2k+1))^(λ(1-δ)) (k+2)^(-3δ-λ(1-δ)), {k,m,∞}]

