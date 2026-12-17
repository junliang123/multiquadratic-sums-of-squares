"""Exact checks for the four-position argument. Python 3.10+, standard library."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path


def check(test, reason):
    if not test:
        raise AssertionError(reason)


def det(rows):
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def act(P, x):
    a,b,c,d = P
    u,v,f = x
    return (a*a*u+2*a*b*v+b*b*f, a*c*u+(a*d+b*c)*v+b*d*f,
            c*c*u+2*c*d*v+d*d*f)


def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))


def scale(t, x):
    return tuple(t*a for a in x)


def binary(x):
    a,b,c = x
    return a*c-b*b


def cross(x, y):
    a,b,c = x
    d,e,f = y
    return b*f-c*e,c*d-a*f,a*e-b*d


def outer(x):
    a,b = x
    return a*a,a*b,b*b


def lattice():
    # Signed rows exercise the entire congruence module. No PSD hypothesis here.
    tested = nonzero = trans = 0
    for b,L in [(3,5),(5,3),(15,77),(21,55),(9,25),(25,27)]:
        for t in range(-9,10):
            s = (t*pow(2,-1,b*L)) % (b*L)
            P = b,(-s)%b,0,1
            rows = []
            for m,n,l in product(range(-1,2), repeat=3):
                if not (m or n or l):
                    continue
                row = act((1,-s,0,1),(m*b*L,n*b,l))
                x,y,z = row
                check((4*x+4*t*y+t*t*z)%(b*L) == (2*y+t*z)%b == 0,
                      "congruences after clearing halves")
                rows.append(row)
                v = act(P,(m,n,l))
                check(binary(v) == b*b*(m*l-n*n), "determinant at index b")
                for k in (-5,0,7):
                    Pnew = b,P[1]-k,0,1
                    check(act((1,-k,0,1),v) == act(Pnew,(m,n,l)), "new origin")
                    check((2*Pnew[1]+t+2*k)%b == 0, "new lattice")
                    trans += 1
            for tri in combinations(rows,3):
                d = det(tri)
                check(d % (b*b*L) == 0, "volume")
                tested += 1
                nonzero += int(d != 0)
    return dict(triples=tested, nonzero=nonzero, recenterings=trans)


def affine():
    # Three independent rows with different positive semidefinite inputs.
    # The four positions also test the elimination after denominators are cleared.
    checked = forced = 0
    states = [(1,1,1),(5,2,2),(4,-2,3),(9,0,4),(0,0,3)]
    for inputs in product(states,repeat=4):
        X = [act((1,k,0,1),h) for k,h in zip((0,9,21,1003),inputs)]
        x0 = X[:3]
        D = det(x0)
        check(D != 0, "three separated positions")
        alpha = cross(*list(zip(*x0))[1:])
        check(tuple(sum(a*v for a,v in zip(alpha,col)) for col in zip(*x0))
              == (D,0,0), "weights")
        for j in range(-2,3):
            P = (1,j,j,1+j*j)
            for t in (-2,0,3):
                F = [sub(x,act(P,sub(x,(t*x[2],0,0)))) for x in X]
                check(det(F[:3]) == 2*t*j*j*D, "operator determinant")
                # lambda is the assigned multiple of the bottom coordinate.
                w = [t*x[2] for x in X]
                C = [det([tuple(w[i] if q==p else X[i][q] for q in range(3))
                          for i in range(3)]) for p in range(3)]
                check(C == [0,0,D*t], "Cramer numerators")
                check(sum(x*y for x,y in zip(C,X[3])) == D*w[3], "fourth point")
                checked += 1
                forced += int(j != 0 and t != 0)
    return dict(variable_input_tests=checked, nonzero_operator_cases=forced)


def character():
    # Twice-integral, half-step input. Choose a row for each nonempty character.
    # Clear the common denominator bL. These examples exercise the reduction,
    # including cases when a nonconstant total Gram has integral coordinates.
    tested = integral = active = coupled = 0
    for b,L in [(3,5),(5,7),(15,11),(5,29)]:
        for t in range(1,12,2):
            s = t*pow(2,-1,b*L) % (b*L)
            for k in (-2,0,3):
                for ai in product(range(-7,8),repeat=3):
                    nums = []
                    for T,a in zip((b,L,b*L),ai):
                        r = (-(s+k)*a+T//2)%T-T//2
                        check((2*r+(t+2*k)*a)%T == 0, "row congruence")
                        nums.append(scale((b*L)//T,outer((r+k*a,a))))
                    Q = nums[0]
                    F = tuple(x+y for x,y in zip(*nums[1:]))
                    ell = 4*F[0]+4*t*F[1]+t*t*F[2]
                    check(ell%(L*L) == 0, "L projection")
                    check(binary(Q) == 0 and binary(F) >= 0, "PSD")
                    tested += 1
                    if all((u+v)%(b*L) == 0 for u,v in zip(Q,F)):
                        integral += 1
                        check(all(x%L == 0 for x in F), "integral bF")
                        check(ell%(b*L*L) == 0 and (2*F[1]+t*F[2])%(b*L) == 0,
                              "both congruences")
                        active += int(F[2] > 0)
                        coupled += int(all(a%T for a,T in zip(ai,(b,L,b*L))))
    check(active >= coupled > 0, "nontrivial finite cases")
    return dict(character_rows=tested, integral_gram=integral, integral_with_negative_L=active, coupled=coupled)


def two_blocks():
    # Two elementary 3-by-2 blocks. Enumerate integral columns in six rows.
    # At most six nonzero rows are needed for a competing representation:
    # each block alone uses at most three, before any orthogonality tests.
    rows = [(1,0,0,0),(0,1,0,0),(1,1,0,0),(0,0,1,0),(0,0,0,1),(0,0,1,1)]
    columns = {0:[],1:[],2:[]}
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    for v in product((-1,0,1),repeat=6):
        d = dot(v,v)
        if d <= 2:
            columns[d].append(v)
    def normal(rows):
        return tuple(sorted(max(t,tuple(-x for x in t)) for t in rows if any(t)))
    def strip(a,b):
        return sum(1<<i for i,pair in enumerate(zip(a,b)) if any(pair))
    choices = []
    for mask in range(8):
        entries = [rows[j][:2] for j in range(3) if mask>>j & 1]
        u,v,f = (sum(x[t]*x[s] for x in entries) for t,s in [(0,0),(0,1),(1,1)])
        pairs = []
        for a in columns[u]:
            for b in columns[f]:
                if dot(a,b) == v:
                    check(normal(zip(a,b)) == normal(entries), "one block")
                    pairs.append((a,b,strip(a,b)))
        choices.append(pairs)
    seen = set()
    total = accepted = 0
    for mask in range(64):
        subrows = [rows[i] for i in range(6) if mask>>i & 1]
        gram = tuple(sum(v[i]*v[j] for v in subrows) for i in range(4) for j in range(i,4))
        seen.add(gram)
        count = 0
        for a,b,U in choices[mask%8]:
            for c,d,V in choices[mask//8]:
                total += 1
                if U&V:
                    check(any(dot(x,y) for x in (a,b) for y in (c,d)), "overlap")
                else:
                    # row disjointness and the two orbit checks imply the full orbit
                    count += 1
        check(count>0, "admissible representation")
        accepted += count
    check(len(seen)==64,"subset Gram separation")
    return dict(single_block_sizes=list(map(len,choices)), distinct_grams=len(seen),
                ordered_pairs=total, orthogonal_pairs=accepted)


def exponents():
    # Use doubled exponents to include half powers of M, with no floating point.
    R = (6,-24,-50)
    x = (3,-25)
    y = (3,3)
    Q = (20,10,0)
    eps = (0,-26,-52)
    errors = dict(
        volume=2*(3*14-43), mixed=max(R[0]+R[2],2*R[1]),
        horizontal=2*x[0]-8,
        bottom=max(2*x[1]+Q[0],x[0]+x[1]+Q[1],2*x[0]+eps[2]),
        middle=max(y[1]+x[1]+Q[0], x[1]+y[0]+Q[1], eps[1],x[0]+y[0]+eps[2]),
        first_cramer=2*max(2-4,3-8), second_cramer=2*(3-4))
    check(all(v < 0 for v in errors.values()), "all norm errors decay")
    check((14-5)+max(5-1,4) == 13, "count")
    return dict(twice_error_exponents=errors, count_exponent=13, length_exponent=14)


def main():
    parser = ArgumentParser()
    parser.add_argument("--check", action="store_true")
    script = Path(__file__)
    out = script.with_suffix(".json")
    result = dict(status="PASS",script_sha256=sha256(script.read_bytes()).hexdigest(),
                  scope="Finite arithmetic and exponent checks only.",
                  lattice=lattice(),operator=affine(),characters=character(),powers=exponents(),direct_sum=two_blocks())
    content = (json.dumps(result,ensure_ascii=False,indent=2)+"\n").encode()
    if parser.parse_args().check:
        check(out.read_bytes() == content, "record differs")
    else:
        out.write_bytes(content)
    print(content.decode())


if __name__ == "__main__":
    main()
