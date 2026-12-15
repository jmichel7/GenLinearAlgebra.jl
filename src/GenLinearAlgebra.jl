"""
GenLinearAlgebra: linear algebra over arbitrary fields and rings

The  `LinearAlgebra`  package  in  Julia  is  not  suitable  as  a  general
mathematics  package: it assumes  the field is  the Real or Complex numbers
and  uses floating  point to  do approximate  computations. For example the
invertible  rational matrix `[1//(n+m) for  n in 1:11, m  in 1:11]` has for
`LinearAlgebra` a `rank` of 10 and a `Float64` nullspace of dimension 1.

Here we are interested in functions which work over any field (or sometimes
any ring) and do exact computations.

For more information, look at
[`echelon!`](@ref),
[`rowspace`](@ref),
[`independent_rows`](@ref),
[`in_rowspace`](@ref),
[`intersect_rowspace`](@ref),
[`lnullspace`](@ref),
[`GenLinearAlgebra.nullspace`](@ref),
[`GenLinearAlgebra.rank`](@ref),
[`solutionmat`](@ref),
[`charpoly`](@ref),
[`comatrix`](@ref),
[`permanent`](@ref),
[`symmetric_power`](@ref),
[`exterior_power`](@ref),
[`ratio`](@ref),
[`diagconj_elt`](@ref),
[`transporter`](@ref),
[`bigcell_decomposition`](@ref),
[`words_mats`](@ref),
[`all_ge_1`](@ref)
"""
module GenLinearAlgebra
using Combinat: combinations, multisets, tally
using LinearAlgebra: det_bareiss, exactdiv, tr
export echelon!, exterior_power, comatrix, bigcell_decomposition,
  ratio, charpoly, solutionmat, transporter,
  permanent, symmetric_power, diagconj_elt, lnullspace,
  intersect_rowspace, in_rowspace, rowspace, independent_rows,
  words_mats, all_ge_1

"""
`echelon!(m::AbstractMatrix)`

puts  `m` in echelon  form in-place and  returns:

(`m`, indices of linearly independent  rows of original `m`)

The  echelon form transforms the  rows of m into  a particular basis of the
rowspace. The first non-zero element of each line is 1, and such an element
is  also the only non-zero in its  column.

This  function  works  over  any  field  (it  is just assumed that non-zero
entries  of `m` are  invertible, and have `iszero` and `isone` methods, but
*it is not assumed* that their type has a `zero` or `one` method).
```julia-repl
julia> m=[1 1 1 0;0 1 1 0;1 0 0 0;1 1 1 1]//1
4×4 Matrix{Rational{Int64}}:
 1  1  1  0
 0  1  1  0
 1  0  0  0
 1  1  1  1

julia> echelon!(m)
(Rational{Int64}[1 0 0 0; 0 1 1 0; 0 0 0 1; 0 0 0 0], [1, 2, 4])
```
"""
function echelon!(m::AbstractMatrix)
  rk=0
  inds=collect(axes(m,1))
  for k in axes(m,2)
    j=findfirst(!iszero,@view m[rk+1:end,k])
    if j===nothing continue end
    j+=rk # m[j,k]!=0
    rk+=1
    if rk!=j Base.swaprows!(m,j,rk)
      inds[j],inds[rk]=inds[rk],inds[j]
    end
    if !isone(m[rk,k])
      @views m[rk,:].*=inv(m[rk,k])
    end
    for j in axes(m,1)
      if rk!=j && !iszero(m[j,k])
        a=m[j,k]; for i in axes(m,2) m[j,i]-=a.*m[rk,i] end
      # @views m[j,:].-=m[j,k].*m[rk,:] # allocates in julia 1.13
      end
    end
  end
  m,@view inds[1:rk]
end

"""
`rowspace(m::AbstractMatrix)`

returns a canonical form of the rowspace of `m` (the vector space generated
by  the rows of `m`),  the echelon form. This  is a particular basis of the
rowspace  of `m`: the first non-zero element of each line is 1, and such an
element  is also the only non-zero  element in its column.

Matrices are multiplied by `1//1` before applying this function, which make
it work over some rings: for instance, this converts integers to rationals.
```julia-repl
julia> m=[1 2;2 4;5 6]
3×2 Matrix{Int64}:
 1  2
 2  4
 5  6

julia> rowspace(m)
2×2 view(::Matrix{Rational{Int64}}, 1:2, :) with eltype Rational{Int64}:
 1  0
 0  1

julia> rowspace(m')
2×3 view(::Matrix{Rational{Int64}}, 1:2, :) with eltype Rational{Int64}:
 1  2  0
 0  0  1
```
"""
function rowspace(m::AbstractMatrix)
  # *1//1 makes a copy and ensures Integer matrices become Rational
  # no effect on float matrices
  m,inds=echelon!(m*1//1)
  @view m[1:length(inds),:]
end

"""
`independent_rows(m::AbstractMatrix)`

returns   the  indices   of  a   set  of   independent  rows  of  `m`  (the
lexicographically first such set).
```julia-repl
julia> m=[1 2;2 4;5 6]
3×2 Matrix{Int64}:
 1  2
 2  4
 5  6

julia> independent_rows(m)
2-element view(::Vector{Int64}, 1:2) with eltype Int64:
 1
 3
```
"""
independent_rows(m::AbstractMatrix)=last(echelon!(m*1//1))
  # *1//1 makes a copy and ensures Integer matrices become Rational
  # no effect on float matrices

"""
`GenLinearAlgebra.rank(m::AbstractMatrix)`

computes  exactly  the  rank  of  `m`.  Not  exported  to not conflict with
`LinearAlgebra`.

```julia-repl
julia> hilbert(r)=[1//(n+m) for n in 1:r, m in 1:r];

julia> LinearAlgebra.rank(hilbert(11))
10

julia> GenLinearAlgebra.rank(hilbert(11)) # correct value
11
```
"""
rank(m::AbstractMatrix)=length(independent_rows(m))

"""
`GenLinearAlgebra.nullspace(m::AbstractMatrix)`

computes the right nullspace of `m`, a matrix whose columns form a basis of
the  space  of  the  vectors  `v`  such  that  `iszero(m*v)`.  Contrary  to
`LinearAlgebra.nullspace`   this  function  is   type-preserving  when  the
elements  of `m` belong to a field,  for instance the nullspace of a matrix
of  rationals has the same type; also the nullspace of an integer matrix is
a rational matrix. Not exported to avoid conflict with `LinearAlgebra`.
```julia-repl
julia> m=[1 2 5;2 4 6]
2×3 Matrix{Int64}:
 1  2  5
 2  4  6

julia> GenLinearAlgebra.nullspace(m)
3×1 Matrix{Rational{Int64}}:
 -2
  1
  0
```
```julia-rep1
julia> LinearAlgebra.nullspace(m)
3×1 Matrix{Float64}:
 -0.8944271909999162
  0.4472135954999574
  3.3306690738754696e-16
```
"""
function nullspace(m::AbstractMatrix)
  if isempty(m) c=zero(eltype(m)) else c=m[1,1]*1//1 end
  # if m nonempty does not need zero and one of eltype(m) but only of c
  m=rowspace(m)
  z=fill(zero(c),size(m,2),size(m,2))
  j=1
  for i in axes(m,1)
    while iszero(m[i,j]) j+=1 end
    for k in j:size(m,2) z[j,k]=-m[i,k] end
  end
  n=filter(i->iszero(z[i,i]),axes(m,2))
  for i in n z[i,i]=one(c) end
  z[:,n]
end

"""
`lnullspace(m::AbstractMatrix)`

The left nullspace of `m`, that is a matrix whose rows form a basis
of the space of vectors `v` such that `iszero(permutedims(v)*m)`.
"""
lnullspace(m::AbstractMatrix)=permutedims(nullspace(permutedims(m)))

"""
`intersect_rowspace(m::AbstractMatrix,n::AbstractMatrix)`

The intersection of the rowspaces of `m` and `n`.
"""
function intersect_rowspace(m::AbstractMatrix,n::AbstractMatrix)
  mat=rowspace([m m;n zero(n)])
  in=mat[:,size(m,2).+axes(m,2)]
  in=in[count(!iszero,eachrow(mat[:,axes(m,2)]))+1:end,:]
  in[1:count(!iszero,eachrow(in)),:]
end

"""
`in_rowspace(v::AbstractVector,m::AbstractMatrix)`

whether  `v`  is  in  the  rowspace  of  `m`.  The  matrix `m` should be an
echelonized matrix like what is returned by the function `rowspace`.
"""
function in_rowspace(v::AbstractVector,m::AbstractMatrix)
  res=zero(@view m[1,:])
  j=1
  for i in axes(m,1)
    while iszero(m[i,j]) j+=1 end
    @. @views res+=v[j].*m[i,:]
  end
  res==v
end

# see Cohen computational algebraic number theory 2.2.7
function charpolyandcomatrix(m)
  C=one(m)
  res=C
  n=size(m,1)
  a=ones(eltype(m),n+1)
  for i in 1:n
    if i==n res=(-1)^(n-1)*C end
    C*=m
    a[n+1-i]=exactdiv(-tr(C),i)
    if i!=n C+=a[n+1-i].*one(C) end
  end
  a,res
end

"""
`comatrix(M::Matrix)`

is defined by `comatrix(M)*M=det(M)*one(M)`.
This function works over any torsion-free ring.
"""
comatrix(m)=last(charpolyandcomatrix(m))

#charpoly(m)=first(charpolyandcomatrix(m)) # does not work on finite fields

"""
`charpoly(M::AbstractMatrix)`

The  characteristic  polynomial  of  `M`  (as  a  `Vector` of coefficients,
starting with the constant coefficient), using Berkowitz's algorithm, which
works over any ring.
"""
function charpoly(A::AbstractMatrix)
  n=size(A,1)
  if n!=size(A,2) error("the matrix should be square") end
  if n==0 return [one(eltype(A))] end
  P=[1,-A[1,1]] # characteristic polynomial of submatrix [A[1,1];;]
  for r in 2:n
    A_prev=@view A[1:r-1, 1:r-1]
    R=transpose(@view A[r, 1:r-1])
    Y=[1,-A[r,r]]
    V=A[1:r-1,r]
    for k in 3:r+1
      push!(Y,-R*V)
      if k<r+1 V=A_prev*V end
    end
    # multiply by Toeplitz matrix of size (r+1)xr from Y
    P=[0<=i-j<=r ? Y[i-j+1] : zero(A[1,1]) for i in 1:r+1, j in 1:r]*P
  end
  reverse(P)
end

"""
`bigcell_decomposition(M [, b])`

`M` should be a square matrix, and `b` specifies a block structure for `M`;
it  is a partition of `1:size(M,1)`. If `b` is not given, the trivial block
structure `[[i] for i in axes(M,1)]` is assumed.

The  function decomposes  `M` as  a product  `P₁ L  P` where, for the block
structure   `b`,   `P`   is   upper   block-unitriangular,  `P₁`  is  lower
block-unitriangular  (with identity diagonal blocks  in both cases) and `L`
is  block-diagonal. If `M` is symmetric then `P₁` is the transposed of `P`.
The   result  is  the  triple  `(P₁,L,P)`.  The  only  condition  for  this
decomposition  of `M` to be possible is that the principal minors according
to  the  block  structure  be  invertible.  This  routine  is  used  in the
Lusztig-Shoji  algorithm for computing the  Green functions and the example
below is extracted from the computation of the Green functions for `G₂`.

```julia-repl
julia> using LaurentPolynomials

julia> @Pol q
Pol{Int64}: q

julia> M=[q^6 q^0 q^3 q^3 q^5+q q^4+q^2; q^0 q^6 q^3 q^3 q^5+q q^4+q^2; q^3 q^3 q^6 q^0 q^4+q^2 q^5+q; q^3 q^3 q^0 q^6 q^4+q^2 q^5+q; q^5+q q^5+q q^4+q^2 q^4+q^2 q^6+q^4+q^2+1 q^5+2*q^3+q; q^4+q^2 q^4+q^2 q^5+q q^5+q q^5+2*q^3+q q^6+q^4+q^2+1]
6×6 Matrix{Pol{Int64}}:
 q⁶     1      q³     q³     q⁵+q        q⁴+q²
 1      q⁶     q³     q³     q⁵+q        q⁴+q²
 q³     q³     q⁶     1      q⁴+q²       q⁵+q
 q³     q³     1      q⁶     q⁴+q²       q⁵+q
 q⁵+q   q⁵+q   q⁴+q²  q⁴+q²  q⁶+q⁴+q²+1  q⁵+2q³+q
 q⁴+q²  q⁴+q²  q⁵+q   q⁵+q   q⁵+2q³+q    q⁶+q⁴+q²+1

julia> bb=[[2],[4],[6],[3,5],[1]];

julia> L=bigcell_decomposition(M,bb);

julia> L[3]
6×6 Matrix{Pol{Int64}}:
 1    0  0    0    0        0
 q⁻⁶  1  q⁻³  q⁻³  q⁻¹+q⁻⁵  q⁻²+q⁻⁴
 0    0  1    0    0        0
 q⁻³  0  0    1    q⁻²      q⁻¹
 q⁻¹  0  0    0    1        0
 q⁻²  0  q⁻¹  0    q⁻¹      1

julia> L[2]
6×6 Matrix{Pol{Int64}}:
 q⁶-q⁴-1+q⁻²  0   0            0     0            0
 0            q⁶  0            0     0            0
 0            0   q⁶-q⁴-1+q⁻²  0     0            0
 0            0   0            q⁶-1  0            0
 0            0   0            0     q⁶-q⁴-1+q⁻²  0
 0            0   0            0     0            q⁶-1

julia> M==prod(L)
true
```
"""
function bigcell_decomposition(M,b=map(i->[i],axes(M,1));sym=M==permutedims(M))
  L=one(M)
  P=one(M)
  block(X,i,j)=view(X,b[i],b[j])
  if sym
    for j in eachindex(b)
      block(L,j,j).=block(M,j,j)
      for k in 1:j-1
        block(L,j,j).-=block(P,j,k)*block(L,k,k)*permutedims(block(P,j,k))
      end
      cb=comatrix(block(L,j,j))
      db=det_bareiss(block(L,j,j))
      for i in j+1:length(b)
        block(P,i,j).=block(M,i,j)
        for k in 1:j-1
          block(P,i,j).-=block(P,i,k)*block(L,k,k)*permutedims(block(P,j,k))
        end
        block(P,i,j).=(block(P,i,j)*cb).//db
      end
    end
    P,L,permutedims(P)
  else
    tP=one(M)
    for j in eachindex(b)
      block(L,j,j).=block(M,j,j)
      for k in 1:j-1
        block(L,j,j).-=block(P,j,k)*block(L,k,k)*block(tP,k,j)
      end
      cb=comatrix(block(L,j,j))
      db=det_bareiss(block(L,j,j))
      for i in j+1:length(b)
        block(P,i,j).=block(M,i,j)
        for k in 1:j-1
          block(P,i,j).-=block(P,i,k)*block(L,k,k)*block(tP,k,j)
        end
        block(P,i,j).=(block(P,i,j)*cb).//db
        block(tP,j,i).=block(M,j,i)
        for k in 1:j-1
          block(tP,j,i).-=block(P,j,k)*block(L,k,k)*block(tP,k,i)
        end
        block(tP,j,i).=(cb*block(tP,j,i)).//db
      end
    end
    P,L,tP
  end
end

"""
`exterior_power(mat,n)`

`mat`  should be a square matrix.  The function returns the `n`-th exterior
power  of  `mat`,  in  the  basis naturally indexed by`combinations(1:r,n)`
where`r=size(mat,1)`

```julia-repl
julia> M=[1 2 3 4;2 3 4 1;3 4 1 2;4 1 2 3]
4×4 Matrix{Int64}:
 1  2  3  4
 2  3  4  1
 3  4  1  2
 4  1  2  3

julia> exterior_power(M,2)
6×6 Matrix{Int64}:
  -1   -2   -7   -1  -10  -13
  -2   -8  -10  -10  -12    2
  -7  -10  -13    1    2    1
  -1  -10    1  -13    2    7
 -10  -12    2    2    8   10
 -13    2    1    7   10   -1
```
"""
function exterior_power(A,m)
  if iszero(m) return [isempty(A) ? one(eltype(A)) : one(A[1,1]);;] end
  basis=combinations(1:size(A,1),m)
  [det_bareiss(A[i,j]) for i in basis, j in basis]
end

function permanent_row(m::AbstractMatrix,i::Int,sums)
  if i>size(m,1) prod(sums;init=one(m[1,1]))
  else permanent_row(m,i+1,sums)-permanent_row(m,i+1,sums.+m[i,:])
  end
end

"""
`permanent(m)`

returns the *permanent* of the square matrix `m`, which is defined by
``\\sum_{p\\in\\frak S_n}\\prod_{i=1}^n m[i,p(i)]``.

Note the similarity of the definition of  the permanent to the definition
of the determinant.  In  fact the only  difference is the missing sign of
the permutation.  However the  permanent is quite unlike the determinant,
for example   it is  not  multilinear or  alternating.  It   has  however
important combinatorical properties.

```julia-repl
julia> permanent([0 1 1 1;1 0 1 1;1 1 0 1;1 1 1 0]) # inefficient way to compute the number of derangements of 1:4
9

julia> permanent([1 1 0 1 0 0 0; 0 1 1 0 1 0 0;0 0 1 1 0 1 0; 0 0 0 1 1 0 1;1 0 0 0 1 1 0;0 1 0 0 0 1 1;1 0 1 0 0 0 1]) # 24 permutations fit the projective plane of order 2
24
```
"""
function permanent(m::AbstractMatrix)
  n=size(m,1)
  if n!=size(m,2) error("the matrix should be square") end
  if n==0 return one(eltype(m)) end
  (-1)^n*permanent_row(m,1,fill(zero(m[1,1]),n))
end

"""
`symmetric_power(m,n)`

returns the `n`-th symmetric power of the square matrix `m`, in the basis
naturally indexed by `multisets(1:a,n)`, where `a=size(m,1)`.

```julia-repl
julia> m=[1 2;3 4]
2×2 Matrix{Int64}:
 1  2
 3  4

julia> Int.(symmetric_power(m,2))
3×3 Matrix{Int64}:
 1   2   4
 6  10  16
 9  12  16
```
"""
function symmetric_power(A,m)
  basis=multisets(axes(A,1),m)
  [permanent(A[i,j])//prod(factorial,last.(tally(i))) for i in basis, j in basis]
end

"""
`transporter(l1, l2)`

`l1`  and `l2` should be vectors of  the same length of square matrices all
of the same size. The result is a basis of the vector space of matrices `A`
such  that for any `i` we have  `A*l1[i]=l2[i]*A` --- the basis is returned
as  a vector of matrices, empty if the vector space is 0. This is useful to
find whether two representations are isomorphic.
"""
function transporter(l1::Vector{<:Matrix}, l2::Vector{<:Matrix})
  if length(l1)!=length(l2) || isempty(l1) || !allequal(size.(l1)) ||
   !allequal(size.(l2)) || size(l1[1])!=size(l2[1]) ||
   size(l1[1],1)!=size(l1[1],2)
   error("transporter takes as arguments two vectors of same nonzero length of square matrices all of the same size")
  end
  n=size(l1[1],1)
  if n==0 return Matrix{eltype(l1[1])}[] end
  M=Vector{eltype(l1[1])}[]
  for i in 1:n, j in 1:n,  m in 1:length(l1)
    v=zero(l1[1])
    v[i,:].+=@view l1[m][:,j]
    v[:,j].-=@view l2[m][i,:]
    push!(M, vec(v))
  end
  M=rowspace(permutedims(reduce(hcat,M)))
  M=M[filter(i->!iszero(@view M[i,:]),axes(M,1)),:]
  v=nullspace(M)
  if isempty(v) return v end
  map(w->reshape(w,(n,n)), eachcol(v))
end

transporter(l1::Matrix, l2::Matrix)=transporter([l1],[l2])

"""
`ratio(v::AbstractArray,w::AbstractArray)`

ratio `r` such that `v=r.*w`, `nothing` if `v` is not a multiple of `w`.
"""
function ratio(v::AbstractArray, w::AbstractArray)
  i=findfirst(!iszero,w)
  if i===nothing return iszero(v) ? 0//1 : nothing end
  r=(v[i]*1//1)/(w[i]*1//1)
  if v==r.*w return r end
end

"""
`solutionmat(mat,v)`

returns  one solution  `x` of  the equation  `transpose(mat)*x=v` (that is,
expresses  `v` as a linear combination of  the rows of `mat`), or `nothing`
if  no such solution  exists. Similar to  `transpose(mat)\\v` when `mat` is
invertible.

```julia-repl
julia> m=[2 -4 1;0 0 -4;1 -2 -1]
3×3 Matrix{Int64}:
 2  -4   1
 0   0  -4
 1  -2  -1

julia> x=solutionmat(m,[10,-20, -10])
3-element Vector{Rational{Int64}}:
   5
 15//4
   0

julia> m'*x
3-element Vector{Rational{Int64}}:
  10
 -20
 -10

julia> solutionmat(m,[10, 20, -10])
```
"""
function solutionmat(m::AbstractMatrix,v::AbstractVector)
  if length(v)!=size(m,2) error("dimension mismatch") end
  m=m.*one(eltype(v))*1//1
  v=v.*one(eltype(m))*1//1
  r=0
  c=1
  while c<=size(m,1) && r<size(m,2)
    s=findfirst(!iszero,@view m[c,r+1:end])
    if s!==nothing
      s+=r
      r+=1
      piv=inv(m[c,s])
      for i in axes(m,1)
        m[i,s],m[i,r]=m[i,r],m[i,s]*piv
      end
      v[s],v[r]=v[r],v[s]*piv
      for s in 1:size(m,2)
        a=m[c,s]
        if s!=r && !iszero(a)
          v[s]-=a*v[r]
          for i in axes(m,1) m[i,s]-=a*m[i,r] end
        end
      end
    end
    c+=1
  end
  if any(!iszero,@view v[r+1:end]) return nothing end
  h=eltype(m)[]
  s=size(m,1)
  z=zero(eltype(m))
  r=1
  c=1
  while c<=s && r<=size(m,2)
    while c<=s && iszero(m[c,r])
      c+=1
      push!(h, z)
    end
    if c<=s
      push!(h, v[r])
      r+=1
      c+=1
    end
  end
  while c<=s
    push!(h,z)
    c+=1
  end
  return h
end

"""
`solutionmat(m,n::AbstractMatrix)`

return  a matrix `x` such  that `x*m==n`, or `nothing`  when no such matrix
exists. This is interesting when `m` is not invertible.
"""
function solutionmat(m,n::AbstractMatrix)
  if isempty(n) return Matrix{eltype(n*1//1)}(undef,size(n,1),size(m,1)) end
  res=permutedims(reduce(hcat,solutionmat.(Ref(m),eachrow(n))))
  if !any(isnothing,res) res end
end

"""
`diagconj_elt(M,N)`

`M` and `N` must be square matrices of the same size. This function returns
a vector `d` such that `N==inv(Diagonal(d))*M*Diagonal(d)` if such a vector
exists, and `nothing` otherwise.

```julia-repl
julia> M=[1 2;2 1];N=[1 4;1 1]
2×2 Matrix{Int64}:
 1  4
 1  1

julia> diagconj_elt(M,N)
2-element Vector{Rational{Int64}}:
 1
 2
```
"""
function diagconj_elt(M::AbstractMatrix, N::AbstractMatrix)
  if !(size(M,1)==size(M,2)==size(N,1)==size(N,2))
    error("matrices must be square and of the same size")
  end
  if !all(i->M[i,i]==N[i,i],1:size(M,1)) return nothing end
  n=size(M,1)
  d=fill(zero(eltype(M))*zero(eltype(N))*1//1,n)
  for start in 1:n
    d[start]==0 || continue
    d[start]=1
    todo=[start]
    while !isempty(todo)
      i=pop!(todo)
      for j in 1:n
        j==i && continue
        c = if M[i,j]!=0
          N[i,j]==0 && return nothing
          d[i]*N[i,j]//M[i,j] 
        elseif M[j,i]!=0
          N[j,i]==0 && return nothing
          d[i]*M[j,i]//N[j,i]
        else continue end
        if d[j]==0 d[j]=c; push!(todo,j)
        elseif c!=d[j] return nothing end
      end
    end
  end
  if 0 in d return nothing end
  if !all([d[i]*N[i,j]==M[i,j]*d[j] for i in 1:n for j in 1:n])
    return nothing end
  d
end

"""
`words_mats(mats,words)`

given  a list `mats`  of matrices and  a list `words`  of words returns the
list  of the corresponding products of the matrices. The point is that each
subword is evaluated only once.

```julia-repl
julia> R=[[-1 -1 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1], [1 0 0 0; -1 -1 -1 0; 0 0 1 0; 0 0 0 1], [1 0 0 0; 0 1 0 0; 0 -2 -1 -1; 0 0 0 1], [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 -1 -1]]; # 17th representation of F4

julia> words=[Int[], [1,2,3,4,1,2,3,4,1,2,3,4,1,2,3,4,1,2,3,4], [2,3,2,3], [2,1], [1,2,3,4,2,3,2,3,4,3], [1,2,3,4,1,2,3,4,1,2,3,4], [4,3], [1,2,1,3,2,3,1,2,3,4], [1,2,3,4,1,2,3,4,1,2,3,4,1,2,3,4], [1,2,3,4,1,2,3,4], [1,2,3,4], [1], [2,3,2,3,4,3,2,3,4], [1,4,3], [4,3,2], [2,3,2,1,3], [3], [1,2,1,3,2,1,3,2,3], [2,1,4], [3,2,1], [2,4,3,2,3], [1,3], [3,2], [1,2,3,4,1,2,3,4,1,2,3,4,2,3], [1,2,3,4,2,3]];

julia> [tr.(words_mats(R,words))] # 17th character of F4
1-element Vector{Vector{Int64}}:
 [4, 0, 0, 1, -1, 0, 1, -1, -2, 2  …  0, 2, -2, -1, 1, 0, 0, 2, -2, 0]
```
"""
function words_mats(mats,words::AbstractVector{<:AbstractVector{<:Integer}})
  dens=map(x->1,mats)
  if all(m->all(x->x isa Rational,m),mats)
    dens=map(m->lcm(denominator.(m)),mats)
    mats=map((m,d)->numerator.(m.*d),mats,dens)
  end
  words=convert.(Vector{Int},words)
  prods=Dict{Vector{Int},eltype(mats)}(Int[]=>mats[1]^0)
  res(w)=all(isone,@view dens[w]) ? prods[w] :
                                    prods[w]//prod(@view dens[w])
  for i in eachindex(mats) prods[[i]]=mats[i] end
  map(words)do w
    i=0
    while haskey(prods,@view w[1:i])
      if i==length(w) return res(w) end
      i+=1
    end
    while i<=length(w)
      prods[w[1:i]]=prods[w[1:i-1]]*mats[w[i]]
      i+=1
    end
#   println(prod(dens[w])
    res(w)
  end
end

function words_mats(mats,words::AbstractVector{<:Integer}...)
  if length(words)==1 return prod(mats[words[1]];init=one(mats[1])) end
  words_mats(mats,words)
end

"""
`all_ge_1(M::Matrix;approx=x->x)`

This  function determines if a list of real linear forms represented by the
rows  of a  matrix `M`  can be  made simultaneously  `≥1`. The  result is a
vector  `v` such  that `all(≥(1),M*v)`,  or `nothing`  if there  is no such
vector.

`approx(x)`  is a  function giving  an approximate  real value for `x`. For
instance,  setting `approx=Float64` enables to  use this function with real
`Cyc` numbers.
```julia-repl
julia> all_ge_1([1 1 -1;1 -1 1;-1 1 1])
3-element Vector{Float64}:
 1.0
 1.0
 1.0
```
"""
function all_ge_1(M::Matrix;approx=x->x)
  S=independent_rows(M)
  if length(S)<size(M,2)
    # The equations only see M*v, and the projection of v onto rowspace(M)
    # has the same image, so a solution can always be taken in the row space.
    # In the basis R of that space the system becomes
    # (M*R')*w >= 1, where M*R' has full column rank, so recurse and lift back.
    R=rowspace(M)
    w=all_ge_1(M*permutedims(R);approx)
    w===nothing && return nothing
    return permutedims(R)*w
  end
  M0=M
  T=inv(M[S,:])
  M*=T
  M=hcat(fill(-1,size(M,1)),M)
  v=(1:size(S,1)+1)
  id=v.==permutedims(v)
  M=vcat(M,id[2:end,:])
  S=collect(size(M,1)-size(S,1)+1:size(M,1))
  M=permutedims(M)
  while true
    p=findfirst(x->approx(x)<0,M[1,:])
    if p===nothing
      S=T*M[1,end-length(S)+1:end]
      if !all(x->approx(x)>=1,M0*S) error() end
      return S
    end
    q=filter(i->approx(M[i,p])>0,axes(M,1))
    if isempty(q) return nothing end
    i=q[argmin(eachrow(M[q,S])./M[q,p])]
    M[i,:]./=M[i,p]
    for j in axes(M,1) if j!=i M[j,:]-=M[i,:]*M[j,p] end end
    S[i-1]=p
  end
end

end
