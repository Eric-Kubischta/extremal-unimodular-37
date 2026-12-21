// Section 4. The orbit of a short vector. Run alone or via order13_mass.m.
// A row of data is [q,t,h_1,...,h_6]. The sign of t matters because
// we mark a generator nu, not just its line. No lattice data are used.
Z := Integers();
T13 := ZeroMatrix(Z,13,13);
for i in [1..13] do T13[i,(i mod 13)+1] := 1; end for;
assert T13^13 eq IdentityMatrix(Z,13);
E13 := IdentityMatrix(Z,13);

function OrbitGram13(data)
    q := data[1]; t := data[2];
    h := [data[i] : i in [3..8]];
    a := [q] cat h cat [h[7-j] : j in [1..6]];
    rows := [[13] cat [t : i in [0..11]]];
    for i in [0..11] do
        Append(~rows,[t] cat [a[1+((j-i) mod 13)] : j in [0..11]]);
    end for;
    return Matrix(Integers(),rows);
end function;

// Sylvester's criterion, entirely over the integers.
function OrbitCandidates13()
    candidates := [];
    for m in [0..3^6-1] do
        h := [((m div 3^i) mod 3)-1 : i in [0..5]];
        for t in [0,-3,-1,1,3] do
            q := t eq 0 select 2 else 3;
            if q+2*(&+h) ne t^2 then continue; end if;
            data := [q,t] cat h;
            G := OrbitGram13(data);
            if &and[Determinant(Submatrix(G,1,1,j,j)) gt 0 : j in [1..13]] then
                Append(~candidates,data);
            end if;
        end for;
    end for;
    return candidates;
end function;

function OrbitBasis13(x)
    return Matrix(Integers(),[[1 : i in [1..13]]] cat
                             [Eltseq(x*T13^j) : j in [0..11]]);
end function;

// For index d, find an evaluation y -> sum y_i z^i with kernel S.
// An element of order 13 in GF(27) generates it over GF(3).
procedure CheckKernel13(x,d)
    F := GF(d);
    if d eq 13 then
        roots := [F!1];
    else
        assert (d-1) mod 13 eq 0;
        z := PrimitiveElement(F)^((d-1) div 13);
        assert z ne 1 and z^13 eq 1;
        roots := [z^i : i in [1..12]];
    end if;
    good := [u : u in roots | (&+[x[i+1]*u^i : i in [0..12]]) eq 0];
    assert #good eq (d eq 27 select 3 else 1);
    assert &and[(&+[u^i : i in [0..12]]) eq 0 : u in good];
end procedure;

function OrbitCounts13()
    candidates := OrbitCandidates13();
    assert #[v : v in candidates | v[1] eq 2] eq 6;
    assert #[v : v in candidates | v[1] eq 3] eq 76;
    vectors := [E13[1]-E13[i+1] : i in [1..12]];
    for i in [1..11] do
        for j in [i+1..12] do
            for a,b,c in [-1,1] do
                Append(~vectors,a*E13[1]+b*E13[i+1]+c*E13[j+1]);
            end for;
        end for;
    end for;
    indices := [13,27,53,79,131,521];
    indexOfTuple := [0 : data in candidates];
    for x in vectors do
        h := [InnerProduct(x,x*T13^j) : j in [1..6]];
        if Max([Abs(u) : u in h]) gt 1 then continue; end if;
        data := [InnerProduct(x,x), &+Eltseq(x)] cat h;
        pos := Index(candidates,data);
        assert pos ne 0;
        W := OrbitBasis13(x);
        assert W*Transpose(W) eq OrbitGram13(data);
        d := Abs(Determinant(W));
        assert d in indices;
        assert (d eq 13) eq (data[1] eq 2);
        if indexOfTuple[pos] eq 0 then
            CheckKernel13(x,d);
            indexOfTuple[pos] := d;
        else
            assert indexOfTuple[pos] eq d;
        end if;
    end for;
    assert 0 notin indexOfTuple;
    assert Abs(Determinant(OrbitBasis13(E13[1]+E13[2]-E13[4]))) eq 27;
    return [#[v : v in indexOfTuple | v eq d] : d in indices];
end function;

OrbitCounts := OrbitCounts13();
assert OrbitCounts eq [6,16,24,12,12,12];
print "Oriented orbit counts for 13,27,53,79,131,521:",OrbitCounts;
print "ORDER-13 ORBIT ASSERTIONS PASSED";
