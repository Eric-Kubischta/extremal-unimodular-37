// Cayley neighbor, Section 3. Run in the directory containing gram_matrix_N.m.
Q := Rationals();

// Standard orthonormal basis of Q^40:
// e, e_i^R, e_i^C, e_i^S, with i in Z/13Z.

E := [Vector(Q, [j eq i select 1 else 0 : j in [1..40]])
      : i in [1..40]];

e  := E[1];
eR := E[2..14];
eC := E[15..27];
eS := E[28..40];

// ---------------------------------------------------------------
// 1. The incidence lattice L (Section 2)
// ---------------------------------------------------------------

// v_ij = e + e_i^R + e_j^C + e_{i+j}^S.

vij := [];
for i in [0..12] do
    for j in [0..12] do
        Append(~vij, e + eR[i+1] + eC[j+1]
                           + eS[((i+j) mod 13)+1]);
    end for;
end for;


vbar := (&+vij)/169;
kappa := (13/4)*vbar;

omegaR := eR[1] - (&+eR)/13;
omegaC := eC[1] - (&+eC)/13;
omegaS := eS[1] - (&+eS)/13;

// Weyl vector rho, with the sign reversed in the symbol block.

rho := &+[(i-6)*(eR[i+1] + eC[i+1] - eS[i+1])
         : i in [0..12]];

// The two glue vectors of Section 2.

s1 := eS[2] - eS[1];

theta := omegaR + 3*omegaC - 4*omegaS;

tau := -4*rho/13 - 2*(omegaR+omegaC-omegaS) - s1;

S40 := Sym(40);

T := S40 ! ([1]
    cat [2+((i+1) mod 13) : i in [0..12]]
    cat [15+((i+3) mod 13) : i in [0..12]]
    cat [28+((i+4) mod 13) : i in [0..12]]);

M := S40 ! ([1]
    cat [2+((2*i) mod 13) : i in [0..12]]
    cat [15+((2*i) mod 13) : i in [0..12]]
    cat [28+((2*i) mod 13) : i in [0..12]]);

C := S40 ! ([1]
    cat [28+((-i) mod 13) : i in [0..12]]
    cat [2+i : i in [0..12]]
    cat [15+((-i) mod 13) : i in [0..12]]);

// Apply a coordinate permutation to an ambient vector.
function ActAmbient(x, g)
    y := Vector(Q, [0 : i in [1..40]]);
    for i in [1..40] do
        y[i^g] := x[i];
    end for;
    return y;
end function;


Z := Integers();
function SpanLat(rows)
    return Lattice(Matrix(Q,[Eltseq(w) : w in rows]));
end function;
function InLat(rows,B)
    H := Matrix(Q,[Eltseq(w) : w in rows]);
    U := H*Transpose(B)*(B*Transpose(B))^(-1);
    return U*B eq H and &and[ Denominator(z) eq 1 : z in Eltseq(U) ];
end function;

gens := vij cat [kappa,theta,tau];
LC := SpanLat(gens);
BC := ChangeRing(BasisMatrix(LC),Q);
assert Determinant(LC) eq 1;
xi := &+[i^2*ActAmbient(theta,T^i) : i in [0..12]];
psi := xi+52*s1;
gamma := vij[2];
gp := gamma-psi/13;
assert [InnerProduct(psi,w) : w in [kappa,theta,tau,gamma]]
       eq [0,-1092,-312,-105];
assert (Z!Norm(psi)) mod 169 eq 143;
rows := [kappa,theta,tau,13*gamma];
for i,j in [0..12] do
    v := vij[13*i+j+1];
    assert (Z!InnerProduct(v,psi)+(j-3*i)^2) mod 13 eq 0;
    Append(~rows,v-((j-3*i)^2 mod 13)*gamma);
end for;
K := SpanLat(rows);
assert Rank(K) eq 37 and Determinant(K) eq 169;
LN := SpanLat(rows cat [gp]);
assert IsIntegral(LN) and Determinant(LN) eq 1;
assert not InLat([gp],BC);
load "gram_matrix_N.m";
B := ChangeRing(B52,Q)/52;
assert B*Transpose(B) eq ChangeRing(G,Q) and Determinant(G) eq 1;
assert InLat(rows cat [gp],B);
assert &and[ (Z!(InnerProduct(B[i],kappa)-G[i,i])) mod 2 eq 0 : i in [1..37] ];
H39 := sub<S40 | T,M^4>;
assert #H39 eq 39;
for g in [T,M^4] do
    assert InLat([ActAmbient(B[i],g) : i in [1..37]],B);
end for;
assert [InnerProduct(psi,ActAmbient(w,T)) : w in [theta,tau]] eq [-1274,1248];
assert [InnerProduct(psi,ActAmbient(w,M^4)) : w in [theta,tau]] eq [-1092,-1508];
// The two small tables in the proof of minimum four.
// Reindex each block, so residues are a*i^2+b, with a=1 or 2.
function BlockMinimum(a,b)
    z := [((a*i^2+6) mod 13)-6+b : i in [0..12]];
    Sort(~z);
    for j in [1..b] do z[14-j] -:= 13; end for;
    assert &+z eq 0 and Max(z)-Min(z) le 13;
    h := &+[x^2 : x in z];
    assert h mod 26 eq 0;
    return h div 26, &and[(x+12) notin z : x in z];
end function;
totals := [
    [[12,22,25,22,25],[24,23,26,20,21],[24,23,20,22,25]],
    [[30,24,20,24,20],[24,21,18,24,27],[18,24,28,21,19]] ];
for a in [1,2] do
    vals := []; gaps := [];
    for b in [0..6] do
        h,hasGap := BlockMinimum(a,b);
        Append(~vals,h);
        Append(~gaps,hasGap);
    end for;
    assert vals eq (a eq 1 select [4,6,7,8,8,9,9] else [10,10,9,8,6,6,5]);
    for pair in [<0,13,1>,<1,19,2>,<3,15,3>] do
        m := pair[1];
        target := pair[2];
        row := [];
        for ell in [0,1,2,4,7] do
            pos := [1+Abs(((3*m+j*ell+6) mod 13)-6) : j in [1,3,9]];
            low := &+[vals[i] : i in pos];
            Append(~row,low);
            if low le target then
                assert low+1 eq target and (&and[gaps[i] : i in pos]);
            end if;
        end for;
        assert row eq totals[a][pair[3]];
    end for;
end for;
print "Both block tables and the two gaps verified.";

// Section 3.3. For m = 4 the three block costs must sum to 18.
// Subtract 13 at the b largest positions. A tie at the boundary
// gives two different lifts of the same minimum cost.
function MinLifts(a,b)
    z := [((a*i^2+6) mod 13)-6+b : i in [0..12]];
    if b eq 0 then return [z]; end if;
    ordered := z;
    Sort(~ordered);
    cut := ordered[14-b];
    large := {i : i in [1..13] | z[i] gt cut};
    tied := {i : i in [1..13] | z[i] eq cut};
    out := [];
    for extra in Subsets(tied,b-#large) do
        take := large join extra;
        w := [i in take select z[i]-13 else z[i] : i in [1..13]];
        assert &+w eq 0 and Max(w)-Min(w) le 13;
        Append(~out,w);
    end for;
    return out;
end function;

// Completing the square shifts the three blocks by a power of T.
// The column and symbol orders are 3*i and 4*i, with inverses 9 and 10.
// For a vector in V, integral pairings with the basis B test membership
// in Lambda_N, since this lattice is unimodular.
other := { Parent(kappa) | };
for k in [1..12] do
    for lam in [0..12] do
        blocks := [MinLifts((j*k) mod 13,(12+j*lam) mod 13) : j in [1,3,9]];
        cost := &+[ &+[u^2 : u in block[1]] : block in blocks ];
        assert cost ge 26*18;
        ok := IsSquare(GF(13)!k) select (lam eq 0) else (lam in {7,8,11});
        assert (cost eq 26*18) eq ok;
        if not ok then continue; end if;
        for r in blocks[1] do
            for c in blocks[2] do
                for s in blocks[3] do
                    z := r cat [c[1+((9*i) mod 13)] : i in [0..12]]
                           cat [s[1+((10*i) mod 13)] : i in [0..12]];
                    w := Vector(Q,[13] cat [1+t : t in z])/13;
                    assert Norm(w) eq 4 and InnerProduct(w,kappa) eq 4;
                    if &and[Denominator(t) eq 1 : t in Eltseq(w*Transpose(B))] then
                        for j in [0..12] do
                            Include(~other,ActAmbient(w,T^j));
                        end for;
                    end if;
                end for;
            end for;
        end for;
    end for;
end for;
cells := {vij[13*i+((3*i) mod 13)+1] : i in [0..12]};
assert #cells eq 13 and #other eq 78 and IsEmpty(cells meet other);

// Independently enumerate the shell from the stored Gram matrix.
L := LatticeWithGram(G);
assert Minimum(L) eq 4 and KissingNumber(L) eq 35594;
W := { Parent(kappa) | };
for pair in ShortVectors(L,4) do
    u := Vector(Q,Eltseq(pair[1]))*B;
    assert Norm(u) eq 4;
    if Abs(InnerProduct(u,kappa)) eq 4 then
        Include(~W, InnerProduct(u,kappa) eq 4 select u else -u);
    end if;
end for;
assert #W eq 91 and W eq (cells join other);
print "The 13 cells and 78 other lifts give the entire set of 91 vectors.";

// The halves of the characteristic vectors are the shadow. Select
// kappa + 2*Lambda_0 by keeping the closest vectors of even norm.
near,shadowMinN := ClosestVectors(LN,kappa/2);
assert shadowMinN eq 13/4 and #near eq 2368;
X13 := [kappa-2*Vector(Q,Eltseq(u)) : u in near | IsEven(Z!Norm(u))];
assert #X13 eq 1184 and &and[Norm(y) eq 13 : y in X13];
pairings := [InnerProduct(y,kappa) : y in X13];
assert [#[v : v in pairings | v eq t] : t in [13,5,1,-3]] eq [1,91,858,234];
assert &+pairings eq 624 and &+[v^2 : v in pairings] eq 416*13;
print "Shadow minimum and characteristic pairings verified.";

A := Matrix(Q,[Eltseq(w) : w in W]);
// The adjacency matrix and the matrix of walk counts in Section 3.3.
H := ChangeRing(A*Transpose(A),Z);
Adj := Matrix(Z,91,91,[t eq 2 select 1 else 0 : t in Eltseq(H)]);
assert &and[ (&+Eltseq(Adj[i])) eq 18 : i in [1..91] ];
D3 := Adj^3;
closed3 := [D3[i,i] : i in [1..91]];
Sort(~closed3);
assert closed3 eq ([102 : i in [1..13]] cat [106 : i in [1..78]]);
D4 := D3*Adj;
diag := [D4[i,i] : i in [1..91]];
Sort(~diag);
assert diag eq ([1548 : i in [1..13]] cat [1584 : i in [1..39]]
                cat [1586 : i in [1..39]]);
for i in [1..91] do
    if D4[i,i] eq 1584 then
        row := Eltseq(D4[i]);
        pos := [j : j in [1..91] | #[t : t in row | t eq row[j]] eq 1];
        assert #pos eq 38;
        assert Rank(Matrix(Q,[Eltseq(A[j]) : j in pos])) eq 37;
    end if;
end for;
print "Neighbor verified. The 38 uniquely determined vectors span rank 37.";
print "Order of the stabilizer of kappa: 39. Full group order: 78.";
