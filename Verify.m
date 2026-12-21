// Extremal unimodular lattices of rank 37
// From a fresh Magma session in this directory, load "Verify.m".
// A syntax error, runtime error or failed assertion terminates this session.
SetLogFile("Rank37-full.txt");
SetQuitOnError(true);
SetAssertions(1);
print "BEGIN RANK-37 CHECKS";

print "Section 2. The Cayley lattice";
load "Cayley_Quick_Verification.m";
storedCayleyGram := G;
load "Cayley_Construction_Full_Certification.m";

// Lattice reduction may choose different bases in different releases.
computedCayleyGram := ChangeRing(GramMatrix(Lambda),Integers());
if computedCayleyGram ne storedCayleyGram then
    assert IsIsometric(LatticeWithGram(computedCayleyGram),
                       LatticeWithGram(storedCayleyGram));
end if;
print "The stored Cayley matrix gives the constructed lattice.";

print "Section 3. The Cayley neighbor";
load "Neighbor_Quick_Verification.m";
load "Neighbor.m";

print "Sections 4 and 5. Mass formula and order 37";
load "Arithmetic.m";

print "Section 5. Orders 7 and 11";
load "SmallPrimes.m";

print "Section 4. The full mass calculation";
load "order13_mass.m";

SetQuitOnError(false);
print "ALL RANK-37 CHECKS PASSED";
UnsetLogFile();
