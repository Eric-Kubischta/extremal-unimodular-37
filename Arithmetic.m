// Short arithmetic checks for Sections 4 and 5. Run in a fresh Magma session.
Q := Rationals();
K<w> := CyclotomicField(12);
function DirichletValue(j,h)
    a := K!0;
    for i in [0..11] do
        x := ((2^i) mod 13)/13;
        if j eq 1 then
            b := x-1/2;
        elif j eq 2 then
            b := x^2-x+1/6;
        else
            b := x^3-3*x^2/2+x/2;
        end if;
        a +:= w^(h*i)*b;
    end for;
    return -13^(j-1)*a/j;
end function;
A := &*[DirichletValue(1,h) : h in [1..11 by 2]];
B := (-1/12)*(&*[DirichletValue(2,h) : h in [2..10 by 2]]);
C := &*[DirichletValue(3,h) : h in [1..11 by 2]];
assert A eq 32/13 and B eq 152/39 and C eq 11700288/13;
total := 1157841/35152;
assert A*B*C eq 2^18*total;
// Moving roots: 170 presentations on the Leech side and 156+14
// on the other. A shell of 468 has three times as many roots as 156.
lower := 170/(52*312)+(156+14/3)/(52*676);
assert lower eq 529/35152;
// Quick addition of the ten minimum-three contributions. The full
// driver recomputes them from the orbits and shell counts.
leech := [19/156,55/104,17/26,69/52,21029/1040];
other := [1/52,77/520,101/520,49/104,1887/208];
contributions := [leech[j]+other[j] : j in [1..5]];
assert contributions eq [11/78,44/65,441/520,187/104,1904/65];
assert &+contributions eq 2555/78;
assert total-lower-(&+contributions) eq 12/936+12/78;
print "Mass formula verified. The neighbor counts are recomputed in order13_mass.m.";

// Section 5, order 37. Enumerate 149 times the norm-three shell of
// the 149-neighbor of Z^37. Indices of the coordinates start at zero
// in the paper and at one in Magma. All dot products below are integral.
Z := Integers();
ell := 149;
n := 37;
e := IdentityMatrix(Z,n);
v := Vector(Z,[(5^i) mod ell : i in [0..n-1]]);
assert Order(GF(ell)!5) eq n and InnerProduct(v,v) mod ell eq 0;
assert #{(s*v[i]) mod ell : i in [1..n], s in [-1,1]} eq 74;
assert not IsSquare(GF(ell)!2);
function Shift37(x,j)
    return Vector(Integers(),[x[1+((i-j) mod 37)] : i in [0..36]]);
end function;

// Integral part: no unit pairs to zero with v modulo ell.
// Signed coordinate shifts let us assume the first coordinate is +1.
seeds := [];
for i in [2..n-1] do
    for j in [i+1..n] do
        for a,b in [-1,1] do
            x := e[1]+a*e[i]+b*e[j];
            if InnerProduct(x,v) mod ell eq 0 then
                Append(~seeds,ell*x);
            end if;
        end for;
    end for;
end for;
assert #seeds eq 18;

// For a nonintegral vector y the residue of ell*y spans the given
// line. Conversely if z = b*v mod ell with b nonzero and z^2 = 0
// mod ell^2, z/ell belongs to the neighbor. Indeed subtract b times
// any norm-integral lift of v/ell. The difference is integral, and
// expansion of the norm gives orthogonality to v mod ell.
//
// Modulo a sign and a shift there are just two residues to lift.
// In a least-absolute-residue vector z, the cheapest change of
// coordinate i adds ell*(ell-2*Abs(z[i])) to the norm. The other
// choices cost at least ell^2. Even the smaller starting norm
// exceeds 2*ell^2, so one such additional ell^2 is too much.
for b in [1,2] do
    z := Vector(Z,[((b*v[i]+74) mod ell)-74 : i in [1..n]]);
    base := InnerProduct(z,z);
    assert base eq (b eq 1 select 61090 else 76735);
    assert base gt 2*ell^2;
    if base gt 3*ell^2 then continue; end if;
    lifts := [z];
    for i in [1..n] do
        d := (z[i] gt 0 select -ell else ell)*e[i];
        extra := [u+d : u in lifts | InnerProduct(u+d,u+d) le 3*ell^2];
        lifts := lifts cat extra;
    end for;
    for u in lifts do
        if InnerProduct(u,u) eq 3*ell^2 then Append(~seeds,u); end if;
    end for;
end for;

shell := {s*Shift37(u,j) : u in seeds, s in [-1,1], j in [0..n-1]};
assert #shell eq 592;
assert &and[InnerProduct(u,u) eq 3*ell^2 : u in shell];
// We may shift both entries of a pair and change both signs. Use
// one representative per signed orbit for the first entry only.
reps := [];
seen := {};
for u in shell do
    if u notin seen then
        Append(~reps,u);
        seen := seen join {s*Shift37(u,j) : s in [-1,1], j in [0..n-1]};
    end if;
end for;
assert #reps eq 8;

// Compare the inner products with translates, first for x alone
// and then for the pair x,y. Both profiles are scaled by 149^2.
x := ell*(e[1]-e[2]-e[6]);
y := ell*(e[1]+e[3]+e[25]);
assert x in shell and y in shell;
function Profile37(u,z,a)
    return [InnerProduct(z,Shift37(u,a*j)) : j in [0..36]];
end function;
first := Profile37(x,x,1);
second := Profile37(x,y,1);
possible := {};
both := {};
for a in [1..36] do
    for u in reps do
        if Profile37(u,u,a) ne first then continue; end if;
        Include(~possible,a);
        if exists{z : z in shell | Profile37(u,z,a) eq second} then
            Include(~both,a);
        end if;
    end for;
end for;
assert possible eq {1,36} and both eq {1};
print "Order 37: shell size, signed orbits, candidates, survivors",
        #shell,#reps,possible,both;
