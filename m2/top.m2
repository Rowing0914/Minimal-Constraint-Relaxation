--- Macaulay2 Functions
--- 2020-05-30
---
--- gb with F4: https://faculty.math.illinois.edu/Macaulay2/doc/Macaulay2-1.12/share/doc/Macaulay2/Macaulay2Doc/html/_groebner__Basis.html
---
--- Settings and constants
needsPackage("MapleInterface");
printWidth = 250; -- long print lines
printingPrecision = 3; -- readable printing precision
TOP_PRECRR = 128; -- implicit precision toRRp precision
E3 = matrix{{1,0,0},{0,1,0},{0,0,1}} 
-- Strings
pad0str = (s,n) -> fold((a,b)->a|b,"",toString \ ((n-length(s)):0)) | s -- pad 0 from left short string to lenth n
-- Numbers
toQQ = (x,n) -> ((round(x*10^n))_QQ)/(10^n) -- convert RR number to QQ number with precision n digits after the decimal point
toRRp = (x) -> toRR(TOP_PRECRR,x) -- preset precision toRR
-- Linear algebra
mat = matrix -- matrix shortcut
inv = inverse -- matrix shortcut
ent = A -> flatten(entries(trn(A))) -- list of elements of a matrix
rdim = A -> numRows(A) -- number of rows
cdim = A -> numColumns(A) -- number of columns
dims = A -> (rdim(A),cdim(A)) -- matrix size
rnum = A -> rdim(A)
cnum = A -> cdim(A)
ones = (m,n) -> trn(mat({toList(m:1)}))*mat({toList(n:1)}) -- matrix of ones
zeros = (m,n) ->0*ones(m,n) -- matrix of zeros
vo = A -> mat(trn({ent A})) -- matrix vectorization
voRow = A -> mat({ent A}) -- matrix vectorization
tra = A -> trace(A) -- trace
trn = A -> transpose(A) -- transposition shortcut
dia = x -> diagonalMatrix(x) -- diagonal matrix shortcut
conj = A -> conjugate(A) -- conjugation
ctran = A -> conj(trn(A)) -- conjugate transpose
eye = n -> dia(ones(n,1))
diag = A -> (n:=min(dims(A)); apply(toList(0..n-1),i->A_(i,i))) -- extract the diagonal from amatrix
wide = A -> (if rdim(A)>cdim(A) then trn(A) else A) -- make matrices wide
tall = A -> (if cdim(A)>rdim(A) then trn(A) else A) -- make matrices tall
fliplr = A -> A_(toList(reverse(0..cdim(A)-1))) -- flip matrix A horizontally
flipud = A -> A^(toList(reverse(0..rdim(A)-1))) -- flip matrix A verically
N2 = x -> first(ent(trn(x)*x)); -- squared euclidean norm of a vector
fnorm = A -> sqrt(tra(ctran(A)*A)) -- Frobenius norm of a complex matrix
Real = A -> matf(A,a->realPart(a))
Imag = A -> matf(A,a->imaginaryPart(a))
CSum = A -> ones(1,rnum(A))*A
CAll = A -> matf(ones(1,rnum(A))*spy(A),a->if a==rnum(A) then 1 else 0)
Not  = A -> ones(rnum(A),cnum(A))-spy(A)
Find = A -> positions(ent(spy(A)),a->a!=0)
ReColsIx = (A,e) -> Find(matf(matcf(matf(Imag(A),a->abs(a)),c->max(c)),x->if x<e then 1 else 0))
ReCols = (A,e) -> Real(A_(ReColsIx(A,e))) 
PosColsIx = A -> Find(CAll(matf(A,a->if a>0 then 1 else 0)))
PosCols = A -> A_(PosColsIx(A))
xx = x -> (if (class(x)===Matrix) then mat{{0,-x_(2,0),x_(1,0)},{x_(2,0),0,-x_(0,0)},{-x_(1,0),x_(0,0),0}}
                                  else mat{{0,-x_(2),x_(1)},{x_(2),0,-x_(0)},{-x_(1),x_(0),0}}) -- 3x3 antisymmetric marix
ll = x -> mat{{-x_(1,2)},{x_(0,2)},{-x_(0,1)}} -- extract line coordinates from the skew symmetric matrix
elm  = (A,B) -> (local a; local b; m:=matrix({apply(flatten(entries(A)),flatten(entries(B)),(a,b)->a*b)}); trn(reshape((ring(m))^(cdim(A)),(ring(m))^(rdim(A)),m)) ) -- elemenetwise matrix division
matf = (A,f) -> ( m:=matrix({apply(flatten(entries(A)),f)}); trn(reshape((ring(m))^(cdim(A)),(ring(m))^(rdim(A)),m)) ) -- apply function to a matrix
matcf = (A,f) -> mat{apply(entries(trn(A)),f)} -- apply function f to folumns of f
mmf = (A,B,f) -> (local a; local b; m:=matrix({apply(flatten(entries(A)),flatten(entries(B)),(a,b)->f(a,b))}); trn(reshape((ring(m))^(cdim(A)),(ring(m))^(rdim(A)),m)) ) -- apply elementwise function to a pair of matrices
coln = A -> ones(1,rdim(A))*elm(A,A) -- matrix column norms
nul1 = (A) -> (local i; a:=wide(A); m:=trn(mat({apply(toList(0..cnum(a)-1),i->(-1)^i*det(submatrix'(a,,{i})))})); if rdim(A)>cdim(A) then trn(m) else m )
adj = A -> (local i; local j; matrix table(cnum(A),cnum(A),(i,j)->((-1)^(i+j))*det submatrix'(A,{j},{i}))) -- adjugate matrix
M2L = A -> (local i; apply(cnum(A),i->A_{i})) -- matrix to list of column vectors
L2M = L -> matrix({L}) -- list of column vectors to matrix
Minors = (n,A) -> ent(gens(minors(n,A))) -- List of n x n minors of matrix A 
maxMinors = A -> ent(gens(minors(min(dims(A)),A))) -- list of maxial minors of matrix A 
maxMinorVec = A -> (X:=tall(A); trn(mat({apply(subsets(rdim(X),cdim(X)),i->det(X^i))}))) -- vectors of maximal minors
spy = A -> matf(A,x->(if x==0 then 0 else 1))
permMats = n->(E:=id_(ZZ^n);apply(permutations toList(0..n-1),i->E^i)) -- List of permuation matrices for n-dimensional linear spaces
--- List manipulation
LIntersect = (A,B) -> (local x; select(A,x->member(x,B)))
LMinus = (A,B) -> (local x; select(A,x->not(member(x,B))))
LZip = (A,B) -> apply(A,B,(a,b)->{a,b})
LReshape = (m,n,L) -> entries trn reshape((ring first L)^m,(ring first L)^n,matrix {L})
LxL = (a,b)->flatten(apply(a,x->apply(b,y->{x,y})))
mean = method()
mean(List) := A -> sum(A)/(#A)
mean(Matrix) := A -> mean(ent A)
var = method()
var(List) := A -> if #A==1 then 0 else sum(A-toList(#A:mean(A)),x->x^2)/(#A-1)
var(Matrix) := A -> var(ent A) 
std = A -> sqrt(var(A))
median = method()
median(List) := A -> (A = sort(A); if odd(#A) then i:={lift((#A-1)/2,ZZ)} else i={lift(#A/2-1,ZZ),lift(#A/2,ZZ)}; mean A_i)
median(Matrix) := A -> median(ent A)
--- Polyomial manipulation
eqnmaxabs = e -> apply(e,e->1/max(ent(gens(content(e)))/abs)*e) -- normalize coeffients of a list of polynomials to be in [-1,1]
primpart = f -> lcm((ent(gens(content(f))))/denominator)*f -- primitive part of a polynomial in ZZ
elemSymPols = x->(S:=subsets(x);apply(apply(toList(1..#x),i->select(S,s->#s==i)),m->sum(apply(m,m->product(m))))) -- elementary symmetriuc polynomials in the list x of variables 
powerSums = (x,n)->apply(toList(1..n),i->sum((y->y^i)\x)) -- power sums up to degree n in the variables listed in x
isRadical = I -> I==(radical I)
--- GB computation via Maple
gbF4Maple = {MapleInOutFile => null} >> opt -> f -> (
    ch:=char(coefficientRing(ring(f#0)));
    redStr:={"[\\(,\\)\\{\\}]",""};
    resStr:={{"\\(","\\("},{"\\)","\\)"},{"\\{","\\{"},{"\\}","\\}"}};
    vi:=support(ideal(f)); -- M2 unknowns 
    vis:=apply(vi,v->toString(v)); -- M2 unknowns strings
    vos:=apply(vis,v->replace(redStr#0,redStr#1,v)); -- Maple unknowns strings
    fvis:=apply(vis,v->fold((q,r)->replace(r#0,r#1,q),v,resStr)); -- generator unknowns string regular expressions
    fs:=apply(f,f->toString(f)); -- generator strings    	   
    fos:=apply(fs,v->fold((q,r)->replace(r#0,r#1,q),v,LZip(fvis,vos))); -- generators in Maple variables	  
    p1:=toString(fos); -- list of generators in Maple format				  
    if ch==0 then (mplCmd:="with(Groebner);returnvalue:=Basis(placeholder1,placeholder2);";) else (
	           mplCmd ="with(Groebner);returnvalue:=Basis(placeholder1,placeholder2,characteristic="|toString(ch)|");";);
    p2:=replace("\\}",")",replace("\\{","tdeg(",toString(vos))); -- monomial ordering in Maple format
    gos:=callMapleRawOut(p1,p2,mplCmd,store=>opt.MapleInOutFile); -- GB in Maple format
    gom:=fold((q,r)->replace(r#0,r#1,q),gos,LZip(vos,vis)); -- GB string in M2 format
    replace(///\\///,//////,gom) -- remove \ inserted by Maple to break the lines
)	     
-- Test whether ideal I is generated by its GB
isIGeneratedByItsGB = I -> (
    if isIdeal(I) then (
       Ig := generators I;	
       Igc := Ig.cache;
       k := keys Igc;
       i:=positions(k,x->instance(x,GroebnerBasisOptions));
       if #i==1 then unbag(Igc#(k#(first(i))).matrix)==Ig else false) else false)	 
-- Transform I to the same I generate by GB computated via Maple, F4 in Macaulay2 or by gb to achieve maximal efficiency
-- Works via Maple in characteristics 0 as well as in prime chacracteritics
IGeneratedByGBofI = {MapleInOutFile => null} >> opt -> I->(if #sequence(I)==0 then ( -- unit tests
	Rn' := QQ[IGBIx1,IGBIx2,MonomialOrder=>Lex];
	Fg' := {IGBIx1^2+IGBIx2^2-2,((3/5)*IGBIx1)^2+((4/5)*IGBIx2)^2-1};
	Id' := ideal(Fg');
	Jd' := IGeneratedByGBofI(Id');
	Rz' := ZZ/7[IGBIx1,IGBIx2,MonomialOrder=>GRevLex];
	Iz' := sub(Id',Rz');
	Jz' := IGeneratedByGBofI(Iz');
	(Id' == Jd', Iz' == Jz', Jz' == IGeneratedByGBofI(Jz')))
    -- the function
    else (if isIGeneratedByItsGB(I) then I 
	  else (mpf := false;
	        J := {};
	        R := ring I;	       
	        F := ent gens I; -- list of generators
	        try (J = gbF4Maple(F,MapleInOutFile=>opt.MapleInOutFile)) then (
	              J = value(J); -- GB from Maple to the current ring
	       	      if instance(J,Symbol) then (
		            mpf = true;
		            print("IGeneratedByGBofI: gbF4Maple empty output, check variable names - going via native Macaulay2 groebnerBasis/gb")) 
		      else (mpf = false;
		            J = matrix {J}))
	        else (mpf = true;
	              print("IGeneratedByGBofI: gbF4Maple call failed going via native Macaulay2 groebnerBasis/gb")); 
	        if (mpf) then (
	              if isQuotientOf(ZZ,coefficientRing ring I) or coefficientRing(ring I) === ZZ then (
	                    print("IGeneratedByGBofI: groebnerBasis: Strategy=>F4");		
       	             	    J = groebnerBasis(I, Strategy=>"F4"))
	              else (print("IGeneratedByGBofI: gb");
		            J = generators gb I));
    	        J = sub(J,R); -- fix case J=|1| to get J = |1_R|
	        forceGB J; 
	        ideal J))
)

reduceCoeffs = (A, I, m) -> transpose sub(last coefficients(A % I, Monomials => m), coefficientRing ring I)
-- the matrix representing multiplication by A in R/I
-- Solve 0-dim system of algebraic equations with QQ coefficients over CC
-- Solving polynomial equations via multiplicative matrix of a random pomynomial in R/I of a radical ideal I for a monomial basis b
-- returns {sols, vars, equation residuals, evaluated monomials, basis b}
SolvePolyEqByEigV = {DebugLevel => 0} >> opt -> X ->
( -- opt = new HashTable from {DebugLevel => 0}
    X = sequence(X); -- variable input must work even for single input
    I:={}; F:={};
    if isIdeal(X#0) then (I=X#0; F=ent gens I) else (F=X#0; I=ideal F); -- Ideal I and the list F of its generators
    R := ring(I); -- ring
    -- handle variable number of input arguments
    r := {}; if #X>3 then r = X#3;
    b := {}; if #X>2 then b = X#2;
    f := 0_R; if #X>1 then f = X#1;
    -- 
    if opt.DebugLevel>0 then print("Equations F = " | toString(F));
    if f==0 then f = random(1, R); -- ((mat(randomMutableMatrix(1,cdim(vars(R)),0.0,100))*trn(vars(R)))_(0,0))_R + 1_R;) else (f = promote(f,R););-- random linear multiplication polynomial;
    if opt.DebugLevel>0 then print("Multiplier f = " | toString(f));
    -- f must not be constant
    if (support(f)=={}) then error("f must not be constant") else if opt.DebugLevel>0 then print("OK - f not constant");
    -- Compute the Groebner basis and install it to the list of known GBs
    try (J := IGeneratedByGBofI I;) 
    else (J = gens gb I;
          forceGB J; 
          J = ideal J);
    -- Find the dimension and the degree of V(I) and check that the dimension=0
    dm := dim(J);
    dg := degree(J);
    if (dm=!=0) then error("dim I(F) must be 0") else if opt.DebugLevel>0 then print("OK - dim(I) = 0, deg(I) = " | toString(dg));
    mJ := rsort(unique(flatten(apply(ent(gens(J)),f->ent(monomials(f)))))); -- monomials of J
    s := {{},{},{}}; vr := {}; vs := {}; re := {}; 
    if all(flatten(mJ/degree),d->d<2) then ( -- a linear system
	(B,A) := coefficients(gens(J),Monomials => mat({mJ})); A = trn(A); -- A x = 0 system
	a := -A_{cdim(A)-1}; -- the right hand side
	A = A_{0..cdim(A)-2}; -- the matrix of the system
	vs = solve(A,a); -- solve the linear syste A x = a
	vr = mJ_{0..#mJ-2}; -- unknowns
	re = apply({ent(vs)},v->apply(F,f->sub(f,apply(vr,v,(b,v)->b=>v)))); -- equation residuals
	s = {ent(vs),vr,re,a2h(vs),trn(B)} -- costruct solutions	
    ) else (
        -- Factor ring
	-- A = R/J; moved inside of babsis
	-- use(R); not needed
	-- The standard monomial basis of A
	B = sub(sort(basis(R/J),MonomialOrder=>Descending),R);
	if b=={} then (b = B;) else (b = mat({b}););
	if opt.DebugLevel>0 then print("Basis b = " | toString(b));
	-- Find the transformation from B to b (b may have more elements than B)
	C := (coefficients(b%J,Monomials => B))_1;
	if numcols B <= numcols b then (iC := trn(C)*inv(C*trn(C));) else (iC = inv(trn(C)*C)*trn(C););
	if eye(cdim(C))=!=sub(iC*C,ZZ) then (error("Bad change matrix from b to B");) else if opt.DebugLevel>0 then (print("OK - the change matrix from b to B is good"););
	-- Reduce f multiple of B by J
	if r=={} then (r = f*B;) else (r = mat({r}););
	if opt.DebugLevel>0 then print("Reduced pols r = " | toString(r));
	-- Multiplicaton matrix of f in R/I wrt B
	MfB := sub(last coefficients(r % J,Monomials => B), coefficientRing ring J); -- wrt the standard monomial basis B
	Mf := iC*MfB*C; -- wrt the given basis b
	if opt.DebugLevel>1 then print("Mf = " | toString(Mf));
	-- Check numerical solutions if computing in QQ
	if (coefficientRing(R)===QQ) then (
	    MR := matf(sub(Mf,QQ),x->toRRp(x)); -- to inexact real numbers in my precision 
	    if opt.DebugLevel>1 then print("Mf_RR = " | toString(MR));
	    (e,v) := eigenvectors(trn(MR)); -- eigenvalues can be computed in inexact complex numbers only
	    if cdim(b)>1 and last(ent(b))==1 then ( -- normalize monomial vectors
		v = v*inv(dia(v^{rnum(v)-1}));  -- normalize to get the evaluation of B on the eigenvectors 
		ix := positions(ent(b),m->(degree(m))#0==1); -- linear monomials
		if set((ent(b))_ix) === set(ent(vars(R))) then ( -- all variables present, then recover solutions
		    vix := v^ix; -- values of variables
		    vr = ent(trn(b_ix)); -- variables 
		    vs = trn(entries(vix)); -- solution list 
		    re = apply(vs,v->apply(F,f->sub(f,apply(vr,v,(b,v)->b=>v)))); -- equation residuals
		    s = {vs,vr,re}) -- solution structure
	        else (
		    vs = trn(sub(last coefficients((vars R) % J,Monomials => B), coefficientRing ring J))*v;
		    vs = transpose entries vs;   
		);
	    );
	    s = join(s,{v,trn(b)}) -- return solutions and the evauations on the basis
	) 
        else (error("Ring =!= QQ");)
    )
)
-- Similarity procrustees problem solver
-- (R*,T*,s*) = argmin_{R,T,s} || Y - (s*R*X + T) ||_F^2, s.t. R in O(3), s > 0 
XY2RTs = method() 
XY2RTs(Matrix, Matrix) := (X,Y) -> ( 
    X0 := X*ones(cdim(X),1)*(1/cdim(X)); 
    Y0 := Y*ones(cdim(Y),1)*(1/cdim(Y)); 
    X1 := X - X0*ones(1,cdim(X)); 
    s1 := matf(coln(X1),x->sqrt(x))*ones(cdim(X1),1)*(1/cdim(X1)); 
    Y1 := Y - Y0*ones(1,cdim(Y)); 
    s2 := matf(coln(Y1),x->sqrt(x))*ones(cdim(Y1),1)*(1/cdim(Y1)); 
    YX := matf(Y1*trn(X1),x->toRRp(x)); 
    (S, U, Vt) := SVD(YX); -- Y1 = R X1 => Y1 X1^T = R
    R := U*Vt*det(U)*det(Vt); 
    print("dets ",S,det(U),det(Vt));
    s := first(ent(s2))/first(ent(s1)); 
    T := Y0 - s*R*X0; 
    (R,T,s))
installMethod(XY2RTs, () -> ( -- unit test when no arguments
    X' := mat{{0_QQ,1,0,0},{0,0,1,0},{0,0,0,1}}; 
    s' := 11/10; 
    R' := c2R(mat{{1_QQ},{2},{3}}); 
    T' := mat{{1},{2},{3}}; 
    Y' := s'*R'*X'+T'*ones(1,cdim(X')); 
    (Ro',To',so') := XY2RTs(X',Y');
    apply({Ro'-R',To'-T',so'-s'},x->norm(x)<1e-15)))
--- Perspective projection
h2a = x -> (local a; (trn(mat(apply(entries(trn(x)),a->a/a_(-1)))))^{0..(rdim(x)-2)}) -- dividing the columns of matrices by their last coorinate
a2h = x -> x || ones(1,cdim(x)) -- add row of ones to a matrix
a2R = (v,c,s) -> v*trn(v) + c*(E3-v*trn(v)) + s*xx(v) -- axis-angle parameterization of rotations
q2R = v -> matrix{{v_(1,0)^2+v_(0,0)^2-v_(2,0)^2-v_(3,0)^2,2*v_(1,0)*v_(2,0)-2*v_(3,0)*v_(0,0),2*v_(1,0)*v_(3,0)+2*v_(2,0)*v_(0,0)},{2*v_(1,0)*v_(2,0)+2*v_(3,0)*v_(0,0),v_(2,0)^2+v_(0,0)^2-v_(1,0)^2-v_(3,0)^2,2*v_(2,0)*v_(3,0)-2*v_(1,0)*v_(0,0)},{2*v_(1,0)*v_(3,0)-2*v_(2,0)*v_(0,0),2*v_(2,0)*v_(3,0)+2*v_(1,0)*v_(0,0),v_(3,0)^2+v_(0,0)^2-v_(1,0)^2-v_(2,0)^2}} -- unit quaternion to rotation matrix
C2R = c -> matrix{{c_(0,0)^2-c_(1,0)^2-c_(2,0)^2+1, 2*c_(0,0)*c_(1,0)+2*c_(2,0), 2*c_(0,0)*c_(2,0)-2*c_(1,0)}, {2*c_(0,0)*c_(1,0)-2*c_(2,0), -c_(0,0)^2+c_(1,0)^2-c_(2,0)^2+1, 2*c_(1,0)*c_(2,0)+2*c_(0,0)}, {2*c_(0,0)*c_(2,0)+2*c_(1,0), 2*c_(1,0)*c_(2,0)-2*c_(0,0), -c_(0,0)^2-c_(1,0)^2+c_(2,0)^2+1}} -- Non-normalized Cayley parameterization of rotations
c2R = c -> (1/(1+c_(0,0)^2+c_(1,0)^2+c_(2,0)^2)*C2R(c)) -- Caley parameterization of rotations
R2c = R -> ll(inv(id_((ring(R))^3)+R)*(id_((ring(R))^3)-R)) -- From rotation R to the Cayley parameterization
--- Radial distortion
ru2u = (u,k) -> u || (ones(1,cdim(u))+k*coln(u)) -- radial undistortion - 1p divivision model
u2ru = (v,k) -> ( -- radial distortion - 1p division model
    local a; local b;
    vv := substitute(v,QQ);
    ru2:= matf(coln(vv),toRRp);
    rd := 1/2*(-2*k*ru2+ones(rdim(ru2),cdim(ru2))-matf(-4*k*ru2+ones(rdim(ru2),cdim(ru2)),sqrt))*(1/k_RR)^2;
    rd  = mmf(rd,ru2,(a,b)->sqrt(a/b));
    s  := mmf(rd,ru2,(a,b)->a/sqrt(b));
    elm(vv,ones(rdim(vv),1)*s)
    )
-- Gauss-Jordan elimination
gjelim = A -> (
    x := local x;
    T := ring(A)[x_1 .. x_(cdim(A))]; 
    X := trn(vars(T));
    G := ideal(sub(A,T)*X); 
    G  = mingens(gb(G)); 
    G  = sort(G,MonomialOrder=>Descending);
    (y,B) := coefficients(G,Monomials=>trn(X));
    sub(trn(B),ring(A)))
-- Remove fractions by row mutiplications
RowDeFract = A -> (
    r := M2L(trn(A)); -- list of row vectprs
    r  = apply(r,r->lcm((ent(r))/denominator)*r);
    trn(L2M(r))
    )
--- Plucker coordinates
-- Plucker Matrix from Plucker coordinates or generators
PLM = X -> (x:=tall(X); 
            if dims(x)==(3,1) then xx(x) 
            else if dims(x)==(4,2) then x_{0}*trn(x_{1})-x_{1}*trn(x_{0})
	                           else mat({{       0,-x_(0,0),-x_(1,0),-x_(2,0)},
		    	                     { x_(0,0),       0,-x_(3,0),-x_(4,0)},
			                     { x_(1,0), x_(3,0),       0,-x_(5,0)},
			                     { x_(2,0), x_(4,0), x_(5,0),       0}}))
-- Plucker coordinates from Plucker matrix or 2x4 or 4x2 matrix
PLC = X -> (if (dims(X)==(3,1) or dims(X)==(1,3)) then tall(X)
            else if dims(X)==(3,3) then gens(kernel(X))
            else if dims(X)==(4,4) then trn(mat({{X_(1,0),X_(2,0),X_(3,0),X_(2,1),X_(3,1),X_(3,2)}})) 
                                   else (-maxMinorVec(X))^{0,1,3,2,4,5})
-- Dual to Plucker matrix
--  sub((1/(gens(radical(minors(4,L))))_(0,0))*promote(adj(L),frac(R)),R)
-- -trn(adj(L^{2,3}_{2,3})) |  trn(adj(L^{0,1}_{2,3})) || trn(adj(L^{2,3}_{0,1})) | -trn(adj(L^{0,1}_{0,1}))
PLD = L -> (if (dims(L)==(3,3) or dims(L)==(3,1)) then L
            else if dims(L)==(4,4) then mat({{ L_(2,2), L_(3,2), L_(1,3),-L_(1,2)},
                                             { L_(2,3), L_(3,3),-L_(0,3), L_(0,2)},
		                             { L_(3,1),-L_(3,0), L_(0,0), L_(1,0)},
		                             {-L_(2,1), L_(2,0), L_(0,1), L_(1,1)}})
                              else PLC(PLD(PLM(L))))
-- Plucker Klein Quadric from Plucker matrix or Plucker coordinates
PKQ = L -> (if dims(L)==(4,4) then (PLD(L)*L)_(0,0)
                              else (PLD(PLM(L))*PLM(L))_(0,0))
-- Plucker coordinate of two incident lines must satisfy the following incidence condition
PLCI = (K,L) -> (trn(L)*fliplr(diagonalMatrix(ring(K),{1,-1,1,1,-1,1}))*K)_(0,0)
-- Robotics
DhVars = n -> c_1..c_n | s_1..s_n | p_1..p_n | q_1..q_n | a_1..a_n | d_1..d_n | (r_1,r_2,r_3,t_1,t_2,t_3) -- Dennavit-Hartenbergh variables for n axes
DhIds = method()
DhIds(ZZ) := n -> flatten(transpose(toList(apply(1..n,i->{c_i^2+s_i^2-1,p_i^2+q_i^2-1})))) -- The i-th DH motion matrix
DhIds(List) := dh -> flatten(transpose(toList(apply(0..#dh-1,i->{dh#i#0^2+dh#i#1^2-1,dh#i#2^2+dh#i#3^2-1}))))
DhM = method() 
DhM(ZZ) := i -> matrix({{c_i,-s_i*p_i, s_i*q_i,a_i*c_i},
   	                {s_i, c_i*p_i,-c_i*q_i,a_i*s_i},
 		        {  0,     q_i,     p_i,    d_i},
		        {  0,       0,       0,      1}})
DhM(List) := v -> (c:=v#0,s:=v#1,p:=v#2,q:=v#3,a:=v#4,d:=v#5;
                    matrix({{c,-s*p, s*q,a*c},
   	                    {s, c*p,-c*q,a*s},
  		            {0,   q,   p,  d},
		            {0,   0,   0,  1}}))
DhMi = method() 
DhMi(ZZ) := i -> (M:=DhM(i); trn(M^{0..2}_{0..2})  | -(trn(M^{0..2}_{0..2})*M^{0..2}_{3..3}) || matrix({{0_(ring(M)),0,0,1}})) -- The inverse of the i-th DH motion matrix
DhMi(List) := v -> (M:=DhM(v); trn(M^{0..2}_{0..2})  | -(trn(M^{0..2}_{0..2})*M^{0..2}_{3..3}) || matrix({{0_(ring(M)),0,0,1}})) -- The inverse of the i-th DH motion matrix

DhFKT = method() 
DhFKT(ZZ) := n -> fold(apply(toList(1..n),i->DhM(i)),(x,y)->x*y) -- DH Forward kinematic task motion matrix for n motion axes 
DhFKT(List) := dh -> fold(apply(#dh,i->DhM(dh#i)),(x,y)->x*y) -- DH Forward kinematic task motion matrix for n motion axes 

t2c = t->(1-t^2)/(1+t^2) -- a rational parameterization of the unit circle
t2s = t->(2*t)/(1+t^2)
DhRandPars = (n,mx) -> (r:=apply(toList(1..n),i->apply(toList(1..4),i->random(mx))); -- random DH parameters for n motion axes
                        flatten(transpose(apply(toList(1..n),i->{c_i=>t2c(r#(i-1)#0),s_i=>t2s(r#(i-1)#0),p_i=>t2c(r#(i-1)#1),q_i=>t2s(r#(i-1)#1),a_i=>r#(i-1)#2,d_i=>r#(i-1)#3})))) 
DhRandParsList = (n,mx) -> (R:=QQ[DhVars(n)]; 
                            M:=DhRandPars(n,mx);
			    apply(toList(1..n),i->{sub(sub(c_i,M),QQ),sub(sub(s_i,M),QQ),sub(sub(p_i,M),QQ),sub(sub(q_i,M),QQ),sub(sub(a_i,M),QQ),sub(sub(d_i,M),QQ)}))

DhEqns = method() 
DhEqns(ZZ,Matrix) := (n,Mh) -> ent((fold(apply(toList(1..floor(n/2)),i->DhMi(i)),(x,y)->y*x)*Mh-fold(apply(toList((floor(n/2)+1)..n),i->DhM(i)),(x,y)->x*y))^{0..2}) | (DhIds(n))_{0..(n-1)} -- DH equations
DhEqns(List,Matrix) := (dh,Mh) -> ent((fold(apply(toList(1..floor(n/2)),i->DhMi(dh#i)),(x,y)->y*x)*Mh-fold(apply(toList((floor(n/2)+1)..n),i->DhM(dh#i)),(x,y)->x*y))^{0..2}) | (DhIds(dh))_{0..(n-1)} -- DH equations





rotationMatrix = (FF, thetaDeg, flag) -> (
    cosT := lift(cos(thetaDeg * pi / 180), QQ);
    sinT := lift(sin(thetaDeg * pi / 180), QQ);

    if flag == "x" then (
        matrix{
            {1, 0, 0},
            {0, cosT, -sinT},
            {0, sinT,  cosT}
        }
    ) else if flag == "y" then (
        matrix{
            { cosT, 0, sinT},
            {    0, 1,    0},
            {-sinT, 0, cosT}
        }
    ) else if flag == "z" then (
        matrix{
            {cosT, -sinT, 0},
            {sinT,  cosT, 0},
            {   0,     0, 1}
        }
    ) else (
        error "Invalid axis flag: use \"x\", \"y\", or \"z\""
    )
)

-- -- Example usage:
-- Rotation = rotationMatrix(175, "x")
-- print(Rotation)
-- exit 0;

-- https://stackoverflow.com/a/15029416/9246727
eulerAngles = R -> (
  theta_x = atan2(R_(2,1), R_(2,2)) * 180/pi;
  theta_y = atan2(-R_(2,0), sqrt(R_(2,1)^2 + R_(2,2)^2)) * 180/pi;
  theta_z = atan2(R_(1,0), R_(0,0)) * 180/pi;
  {theta_x, theta_y, theta_z}
)
-- R0 = {C2R(mat({{1_FF},{1},{1}})), C2R(mat({{1_FF},{2},{3}})), C2R(mat({{3_FF},{1},{2}}))}
-- anglesList = apply(R0, R -> eulerAngles(R))
-- print(anglesList)

minorMatrices = (n, M) -> (
    rows := numRows M;
    cols := numColumns M;

    if n != 2 then error "This version only supports 2×2 minors";
    if (n > rows or n > cols) then error "Minor size too large for matrix";

    -- Get all subsets of row indices and column indices of size 2
    rowSubsets = subsets(toList(0..rows-1), 2);
    colSubsets = subsets(toList(0..cols-1), 2);

    -- Compute all 2x2 minors explicitly using ad - bc
    minorsList = flatten apply(rowSubsets, rowSet -> (
        apply(colSubsets, colSet -> (
            a := M_(rowSet#0, colSet#0);
            b := M_(rowSet#0, colSet#1);
            c := M_(rowSet#1, colSet#0);
            d := M_(rowSet#1, colSet#1);
            a*d - b*c
        ))
    ));
    minorsList
);




-- Generate a random essential matrix
randomEssentialMatrix := () -> (
    E0 := random(CC^3, CC^3); -- 3x3 random matrix
    (S, U, Vt) := SVD(E0);

    -- Enforce determinant constraint: det(U*Vt) = 1
    detUV := det U * det Vt;
    D := diagonalMatrix{1, 1, detUV};

    -- Replace singular values with [1, 1, 0]
    Smod := diagonalMatrix{1_CC, 1_CC, 0_CC};

    -- Reconstruct the essential matrix
    E := U * Smod * Vt;

    E
);

-- === Example
-- E = randomEssentialMatrix()
-- print(E);
-- print(ring E);
-- exit 0;


-- Compute the fundamental matrix
randomFundamentalMatrix := (K) -> (
    E := randomEssentialMatrix();
    F := trn(inv(K)) * E * inv K;
    -- print("Essential matrix:", E);
    -- print("Fundamental matrix:", F);
    F
);

-- -- Example usage
-- FF = CC
-- K := matrix {
--     {200_FF, 0, 150},
--     {0, 100, 120},
--     {0, 0, 1}
-- };
-- F := randomFundamentalMatrix(K);
-- print(SVD(F));
-- print(gens kernel transpose F)


collectFundamentalEpipolePairs = (K, n) -> (
    local Fs, es, F, kerF, e;

    Fs = {};
    es = {};

    while #Fs < n do (
        F := randomFundamentalMatrix(K);
        kerF := gens kernel transpose F;
        if numColumns kerF == 1 then (
            e := kerF;
            -- print("Fundamental matrix F:");
            -- print(F);
            -- print("Right epipole e:");
            -- print(e);
            Fs = append(Fs, F);
            es = append(es, e);
        )
    );

    -- sanity-checks
    assert all apply(Fs, es, (F, e) -> norm((trn F)*e) < 1e-10);  -- if e left-null space?
    assert all apply(Fs, F -> min(first(SVD(F))) < 1e-10);  -- if rank2 F?
    return (Fs, es);
);

-- -- Collect 3 (F, e) pairs
-- FF = CC
-- K := matrix {
--     {200_FF, 0, 150},
--     {0, 100, 120},
--     {0, 0, 1}
-- };
-- F, e = collectFundamentalEpipolePairs(K, 3);
-- print(Fpairs);
-- exit 0;



-- Ref: https://en.wikipedia.org/wiki/Rank_factorization#Construction
rankFactorisation = (A) -> (
    B = reducedRowEchelonForm A;
    pivotList = pivots B;

    -- Get unique pivot rows
    pivotRows = unique apply(pivotList, pair -> pair#0);

    -- Get first pivot in each row (leftmost)
    pivotCols = for r in pivotRows list (first select(pivotList, p -> p#0 == r));
    pivotCols = apply(pivotCols, p -> p#1);

    -- Construct C from pivot columns of A
    C = A_pivotCols;

    -- Construct F from pivot rows of B
    F = B^pivotRows;
    print("C matrix:"); print C;
    print("F matrix:"); print F;

    return (C, F);
)

-- R = QQ
-- A = matrix {
--   {1_R, 0, 0},
--   {0, 1, 0},
--   {0, 0, 0}
-- }
-- -- A = random(QQ^3, QQ^3)
-- print("A matrix:"); print(A)
-- print("Rank of A: ", rank A)
-- (C, F) = rankFactorisation(A)
-- print("C matrix:"); print C
-- print("F matrix:"); print F

-- print("C * F", C * F)
-- print("A", A)
-- print("A == C * F ? "; A == C * F)
-- exit 0;


factoriseRank2BySVD = (A) -> (
    (S, U, Vt) := SVD A;

    -- S is a VerticalList, extract as a flat list of numbers
    Slist = toList S;

    -- Threshold for numerical rank
    tol = 1e-10;
    r = select(Slist, s -> abs s > tol);

    -- Extract U1: first r columns of U
    U1 = U_{0,1};
    -- print("U1 = ", U1);

    -- Build Σ_r from first r singular values
    Sigma_r = diagonalMatrix(Slist_{0, 1});
    -- print("Sigma_r = ", Sigma_r);

    -- Extract V1^T: first r rows of V^T
    V1t = Vt^{0,1};
    -- print("V1t = ", V1t);

    -- Factors
    C = U1;
    F = Sigma_r * V1t;

    return (C, F);
);

-- -- Define matrix A over CC
-- A = random(CC^3, CC^2) * random(CC^2, CC^3); -- 2x3
-- S = first SVD(A)
-- print(min(S))
-- -- === debug: simplest rank2
-- -- A = matrix {
-- --   {1_CC, 0, 0},
-- --   {0, 1, 0},
-- --   {0, 0, 0}
-- -- }
-- (C, F) = factoriseRank2BySVD(A);
-- print(class A, class C, class F);
-- print("A = ", A);
-- print(numrows A, numcols A);
-- print("C = ", C);
-- print(numrows C, numcols C);
-- print("F = ", F);
-- print(numrows F, numcols F);

-- -- Check reconstruction
-- print(norm(A - C*F))



-- Rank computation for CC
rankCC = M -> (
    S = toList first(SVD(M));
    eps = 1e-10;
    #select(S, s -> abs(s) > eps)
)
-- print(rankCC(random(CC^3,CC^2) * random(CC^2,CC^3)))


manualInverse3x3 = (A) -> (
    -- Extract entries
    a11 := A_0_0; a12 := A_0_1; a13 := A_0_2;
    a21 := A_1_0; a22 := A_1_1; a23 := A_1_2;
    a31 := A_2_0; a32 := A_2_1; a33 := A_2_2;

    -- Determinant
    detA := a11*(a22*a33 - a23*a32)
          - a12*(a21*a33 - a23*a31)
          + a13*(a21*a32 - a22*a31);
    -- print "Determinant of A:"; print detA;

    -- Cofactor matrix
    Cof := matrix{
      { +(a22*a33 - a23*a32),  -(a21*a33 - a23*a31), +(a21*a32 - a22*a31) },
      { -(a12*a33 - a13*a32),  +(a11*a33 - a13*a31), -(a11*a32 - a12*a31) },
      { +(a12*a23 - a13*a22),  -(a11*a23 - a13*a21), +(a11*a22 - a12*a21) }
    };
    -- print "Cofactor matrix of A:"; print Cof;

    -- Adjugate (transpose of cofactor)
    adjA := transpose Cof;
    -- print "Adjugate matrix of A:"; print adjA;

    -- Inverse
    Ainv := (1/detA) * adjA;
    B := matrix table(3,3, (i,j) -> Ainv_i_j);  -- Remove a print artifact {-2} by creating a matrix
    -- print "Manual inverse of A:"; print Ainv;

    -- Return the inverse
    Ainv
);

-- -- Example usage:
-- R = QQ[a11,a12,a13,a21,a22,a23,a31,a32,a33];
-- A = matrix{{a11,a12,a13},{a21,a22,a23},{a31,a32,a33}};
-- Ainv = manualInverse3x3(A);
-- AA = random(R^3, R^3);
-- Ainv = sub(Ainv, {a11=>AA_(0,0), a12=>AA_(0,1), a13=>AA_(0,2),
--               a21=>AA_(1,0), a22=>AA_(1,1), a23=>AA_(1,2),
--               a31=>AA_(2,0), a32=>AA_(2,1), a33=>AA_(2,2)});
-- print(Ainv)
-- print(inverse(AA))







end
-- Plucker unit tests
restart
load "top.m2"
R = QQ[x_0..x_3,y_0..y_3,L01,L02,L03,L12,L13,L23,p_(1,1)..p_(3,4)]
X = genericMatrix(R,x_0,4,1) | genericMatrix(R,y_0,4,1)
PM = PLM(X)
PLM(trn(X))-PM
PC = PLC(X)
PLC(trn(X))-PC
PLM(PC)-PM
PLC(PM),PC
PLD(PM)*X
PLM(PLD(PC))*X
PLD(PM)*PM
PM = PLM(mat({{L01,L02,L03,L12,L13,L23}}))
det(PM)-((mingens(minors(1,PLD(PM)*PM)))_(0,0))^2
PKQ(PLC(PM))
PKQ(PLM(X))
PKQ(PLC(X))
trn(PLD(PLC(X)))*PLC(X)
PKQ(PM)-PKQ(PLC(PM))
-- in 2D
X = genericMatrix(R,x_1,3,1)
PM = PLM(X)
PLM(trn(X))-PM
PC = PLC(X)
PLC(trn(X))-PC
PLM(PC)-PM
PLC(PM)-PC
PLD(PM)*X
PLM(PLD(PC))*X
PLD(PM)*PM

-- Derive the Chow form of a line in 3D
restart
load "top.m2"
R = QQ[x_0..x_3,y_0..y_3,z_0..z_3,w_0..w_3,l_0..l_5,k_0..k_5]
X = genericMatrix(R,x_0,4,1) | genericMatrix(R,y_0,4,1)
Y = genericMatrix(R,z_0,4,1) | genericMatrix(R,w_0,4,1)
L = genericMatrix(R,l_0,6,1)
K = genericMatrix(R,k_0,6,1)
I = ideal(det(X|Y)) + ideal(L-PLC(X)) + ideal(K-PLC(Y))
J = eliminate(I,(gens R)_{0..15})
