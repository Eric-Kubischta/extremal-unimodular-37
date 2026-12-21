// Section 5.5. Run in a fresh Magma session. No input files.
// The columns are N_0 (=1),...,N_(3p), followed by H_j for
// 0 <= j <= 4p and p*j = 5 mod 8. N_j INCLUDES H_j.
Z := Integers();
Q := Rationals();
R<q> := PolynomialRing(Z);

// Recover the coefficients in the rank-28 identity. Theta_3,
// Delta_8 and theta_4^4 - theta_2^4 are truncated after degree 3.
for j in [1..3] do
    g := (1-24*q+24*q^2-96*q^3)*(1+2*q)^(28-8*j)
          *(q-8*q^2+28*q^3)^j;
    z := 148*Coefficient(g,1)+16*Coefficient(g,2)+Coefficient(g,3);
    assert z eq (j eq 3 select 1 else 0);
end for;
assert (-4)*2*(-1/16)^3*2^4 eq 1/32;

// On Z^4 + E8^3 compare the squared projection onto Z^4 to
// 4/28 of the full norm. Only the 16 sign vectors contribute
// to the characteristic sum of norm 4.
u0 := (1+2*q)^4;
v0 := (1+240*q^2)^3;
w0 := 28*q*Derivative(u0)*v0-4*q*Derivative(u0*v0);
assert 148*Coefficient(w0,1)+16*Coefficient(w0,2)+Coefficient(w0,3)
       eq 32*16*(28*4-4*4);

// Theta polynomials of Z, B_p, sqrt(p) Z for the scaled dual.
// On the even plane the characteristic vectors are exactly 2B_p.
// The bounds follow from 2*(x+y/2)^2 + p*y^2/2 <= 4p <= 44.
function Factors28(p,characteristic)
    u := R!0; v := R!0; w := R!0;
    for x in [-7..7] do
        if not characteristic or IsOdd(x) then
            if x^2 le 4*p then u +:= q^(x^2); end if;
            if x^2 le 4 then w +:= q^(p*x^2); end if;
        end if;
        for y in [-3..3] do
            if characteristic and (IsOdd(x) or IsOdd(y)) then continue; end if;
            j := 2*x^2+2*x*y+((p+1) div 2)*y^2;
            if j le 4*p then v +:= q^j; end if;
        end for;
    end for;
    return [u,v,w];
end function;

// For each nonempty auxiliary block use P = 28*projection norm
// minus block rank times total norm. These span all differences of
// mean squared projections, including those involving F. The operator
// q*d/dq records the norm in one block of an orthogonal sum.
function Products28(factors,mults,block,limit)
    g := R!1; h := R!1;
    for t in [1..3] do
        b := factors[t]^mults[t] mod q^(limit+1);
        g := (g*b) mod q^(limit+1);
        if t eq block then b := q*Derivative(b); end if;
        h := (h*b) mod q^(limit+1);
    end for;
    return g,h;
end function;

function System28(p,r,js)
    f := 37-(p-1)*r;
    D := GF(p);
    ordinary := Factors28(p,false);
    chars := Factors28(p,true);
    // The extra copies of L use unscaled norms. The F component
    // must vanish, and there are no short characteristic vectors in L.
    extra := [ordinary[3],ordinary[2],ordinary[1]];
    rows := [];
    lineRows := [];
    triples := 0;
    for b in [0..((28-f) div 2)] do
        for a in [0..28-f-2*b] do
            c := 28-f-a-2*b;
            if IsOdd(r+a+b) then continue; end if;
            d := (r+a+b) div 2;
            if not IsSquare(D!((-1)^d*2^b)) then continue; end if;
            triples +:= 1;
            mults := [a,b,c];
            ranks := [a,2*b,c];
            for t in [1..3] do
                h := ranks[t];
                if h eq 0 then continue; end if;
                g,m := Products28(ordinary,mults,t,3*p);
                e,v := Products28(extra,mults,t,3);
                y,z := Products28(chars,mults,t,4*p);
                row := [Z!0 : j in [1..1+3*p+#js]];
                coeffs := [148,16,1];
                for i in [1..3] do
                    // All projection sums use the scaled norm, so
                    // multiply the extra term by p as well as p^(d-1).
                    row[1] +:= coeffs[i]*p^d*Coefficient(28*v-h*i*e,i);
                    poly := 28*m-h*p*i*g;
                    for j in [0..p*i] do
                        row[1+j] +:= coeffs[i]*Coefficient(poly,p*i-j);
                    end for;
                end for;
                poly := 28*z-h*4*p*y;
                for j in [1..#js] do
                    row[1+3*p+j] := -32*Coefficient(poly,4*p-js[j]);
                end for;
                // In the worked example the scaled characteristic
                // norm 28 forces 3+4+21. Each gives 2^7 sign choices
                // per vector in the characteristic shell of norm 3.
                if p eq 7 and f eq 19 and mults eq [4,1,3] then
                    assert js[1] eq 3 and Coefficient(y,25) eq 128;
                    shares := [4,0,21];
                    assert Coefficient(z,25) eq 128*shares[t];
                    assert &and[Coefficient(y,28-j) eq 0 : j in js | j ne 3];
                end if;
                Append(~rows,row);
                if b eq 0 then Append(~lineRows,row); end if;
            end for;
        end for;
    end for;
    return Matrix(Q,rows),triples,Matrix(Q,lineRows);
end function;

// Begin by eliminating H_j for one j, or all of them if omit = 0.
// Then take N_(3p), N_(3p-1), ... in order. A zero in each chosen
// column is a linear constraint on the coefficients of the rows of B.
// Magma's nullspace acts on the left.
function LastRelation28(B,p,js,omit)
    cols := [1+3*p+i : i in [1..#js] | omit eq 0 or js[i] eq omit];
    for k in [0..3*p] do
        W := Matrix(Q,[[B[i,j] : j in cols] : i in [1..Nrows(B)]]);
        K := Nullspace(W);
        if Dimension(K) eq 1 then
            v := Basis(K)[1]*B;
            if v[1] lt 0 then v := -v; end if;
            den := LCM([Denominator(x) : x in Eltseq(v)]);
            z := [Z!(den*x) : x in Eltseq(v)];
            divisor := GCD(z);
            z := [x div divisor : x in z];
            assert &and[z[i] eq 0 : i in cols];
            return z;
        end if;
        Append(~cols,3*p+1-k);
    end for;
    // No unique relation was reached while retaining N_0.
    return [Z!0 : i in [1..Ncols(B)]];
end function;

// A negative H_j coefficient can be absorbed by writing
// N_j = (N_j-H_j) + H_j when the combined coefficient is nonnegative.
function Contradiction28(z,p,js)
    if z[1] le 0 or Min(z[1..1+3*p]) lt 0 then return false; end if;
    for i in [1..#js] do
        h := z[1+3*p+i];
        if h lt 0 then
            if js[i] gt 3*p then return false; end if;
            if z[1+js[i]]+h lt 0 then return false; end if;
        end if;
    end for;
    return true;
end function;

procedure CheckCase(p,r,expectedTriples,expectedRank,expectedOmit)
    f := 37-(p-1)*r;
    js := [j : j in [1..4*p] | (p*j-5) mod 8 eq 0];
    T,count,lines := System28(p,r,js);
    assert count eq expectedTriples and Rank(T) eq expectedRank;
    if p eq 7 and f eq 19 then
        assert Rank(lines) eq 5 and Rank(T) eq 12;
        print "Ranks with lines alone and with B_7:",Rank(lines),Rank(T);
    end if;
    B := BasisMatrix(RowSpace(T));
    omit := -1;
    z := [Z!0 : i in [1..Ncols(B)]];
    for j in js cat [0] do
        z := LastRelation28(B,p,js,j);
        if Contradiction28(z,p,js) then
            omit := j;
            break;
        end if;
    end for;
    // The expected answer enters only after the search.
    assert omit eq expectedOmit and Contradiction28(z,p,js);
    assert Rank(VerticalJoin(T,Matrix(Q,1,#z,z))) eq expectedRank;
    assert z[1] gt 0;
    if f eq 19 then
        assert p eq 7 and js[1] eq 3;
        assert z[1] eq 12 and z[4] eq 138 and z[2+3*p] eq -76;
        assert &and[z[i] ge 0 : i in [1..#z] | i ne 2+3*p];
        // Divide the retained terms by two to get the printed inequality.
        assert (z[4]+z[2+3*p]) div 2 eq 31 and (-z[2+3*p]) div 2 eq 38;
    else
        assert Min(z) ge 0;
        if f eq 7 then
            first := p eq 7 select [2,1] else [6,7,4,1];
            assert z eq (first cat [0 : i in [#first+1..#z]]);
        elif f eq 13 then
            assert z[1] eq 80 and z[2] eq 998;
        else
            assert f eq 17 and z[1] eq 4752 and z[2] eq 6060;
        end if;
    end if;
    print "p, fixed rank, triples, rank:",p,f,count,Rank(T);
    if omit eq 0 then
        print "Eliminate all characteristic columns first.";
    else
        printf "Eliminate H_%o first.\n",omit;
    end if;
    printf "0 = %o",z[1];
    for j in [1..3*p] do
        if z[1+j] ne 0 then printf " + %o*N_%o",z[1+j],j; end if;
    end for;
    for i in [1..#js] do
        x := z[1+3*p+i];
        if x gt 0 then printf " + %o*H_%o",x,js[i]; end if;
        if x lt 0 then printf " - %o*H_%o",-x,js[i]; end if;
    end for;
    printf "\n";
end procedure;

// p, r, expected number of triples, rank, H index (0 = all)
CheckCase(7,5,33,24,0);
CheckCase(7,4,18,18,3);
CheckCase(7,3,8,12,11);
CheckCase(11,3,33,35,0);
CheckCase(11,2,10,20,7);
print "ALL FIVE FIXED LATTICES EXCLUDED";
