"""Exact finite checks for Polynomial invariants and convergence of spectral gradient flow.
Kangsu Kim | ORCID 0009-0003-3133-8151 | KΛRMA Research | KARMA082@proton.me

Large language models (Claude Opus, Gemini, and GPT/Codex) were used in proof search, exact-integer verification, and drafting. I directed the research, set the verification standards, reviewed all results, and take full responsibility for the content.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement as multisets, product
from math import comb, gcd, isqrt
from pathlib import Path
import argparse
import ast
import re
import zlib

ROOT = Path(__file__).resolve().parent
CASES = [(2,2,3,5,1), (1,3,3,5,1), (2,3,3,4,1), (2,3,4,3,1),
         (1,1,2,8,5), (1,1,3,6,20), (1,1,4,6,77), (1,2,3,6,3),
         (2,1,3,6,3), (1,2,4,6,15), (2,2,4,5,2)]
stats = {}


def check(section, condition):
    record = stats.setdefault(section, [0, 0])
    record[0] += 1
    record[1] += int(not condition)


def rank(columns):
    """Fraction-free column elimination. Row labels can be arbitrary tuples."""
    pivots = {}
    for col in columns:
        while col:
            i = min(col)
            if i not in pivots:
                pivots[i] = col
                break
            base = pivots[i]
            a, b = base[i], col[i]
            g = gcd(a, b)
            a, b = a // g, b // g
            col = {j: a*x for j, x in col.items()}
            for j, y in base.items():
                v = col.get(j, 0) - b*y
                if v:
                    col[j] = v
                else:
                    col.pop(j, None)
    return len(pivots)


def shear_images(N, r, k):
    # The diagonal torus requires equal row degrees. Adjacent transvections
    # in both directions generate the other ones by commutators.
    for rows in product(multisets(range(r), k), repeat=N):
        col = Counter()
        for i in range(N):
            for j in (i-1, i+1):
                if 0 <= j < N:
                    for a, x in enumerate(rows[i]):
                        out = list(rows)
                        out[i] = rows[i][:a] + rows[i][a+1:]
                        out[j] = tuple(sorted(rows[j] + (x,)))
                        col[i, j, tuple(out)] += 1
        yield col


def dc_images(r, d, k):
    # Each variable occupies four bits. The output degree is at most ten.
    u = [1 << (4*i) for i in range(4*r)]
    for A, B in product(multisets(u[:2*r], d-k), multisets(range(2*r), k)):
        start = sum(A) + sum(u[2*r+x] for x in B)
        if k == 0:
            yield {start: d}
            continue
        col = Counter()
        for x in B:
            i, j = divmod(x, 2)
            for a, l in product(range(2), range(r)):
                change = u[a*r+i] + u[a*r+l] + u[2*r+2*l+j] - u[2*r+x]
                col[start + change] += 1
        yield col


def algebra(flip):
    for m,n,r,d,want in CASES:
        N = m+n
        dims = [1]
        for k in range(1, d//N+1):
            cols = comb(r+k-1, k)**N
            dims.append(cols - rank(shear_images(N, r, k)))
        print((m,n,r), "degree <=", d, "kernel", sum(dims), dims)
        check("kernels", sum(dims) == want + flip)
    for r, want in [(1,494), (2,12869)]:
        total = 0
        for d in range(1,9):
            for k in range(d+1):
                got = rank(dc_images(r,d,k))
                total += got
                check("Euler/DC", got == comb(2*r+d-k-1,d-k)*comb(2*r+k-1,k) + flip)
        print("Euler/DC", r, total, "of", want)
        check("Euler/DC", total == want + flip)


def tr(a):
    return [list(v) for v in zip(*a, strict=True)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def mul(a,b):
    return [[dot(x,y) for y in tr(b)] for x in a]


def ip(a,b):
    return sum(dot(x,y) for x,y in zip(a,b,strict=True))


def sq(a):
    return ip(a,a)


def add(a,b,s=1):
    return [[x+s*y for x,y in zip(u,v,strict=True)] for u,v in zip(a,b,strict=True)]


def det(a):
    if not a:
        return 1
    return sum((-1)**j*x*det([v[:j]+v[j+1:] for v in a[1:]])
               for j,x in enumerate(a[0]) if x)


def project(a,J):
    return [[v[j] for j in J] for v in a]


def normalize(a,h):
    # For orthogonal rows, the left Gram matrix is diagonal.
    out = []
    for i,row in enumerate(a):
        q2 = dot(row,row)+h*h
        q = isqrt(q2)
        if q*q != q2 or any(dot(row,y) for y in a[:i]):
            raise ValueError("invalid orthogonal frame")
        out.append([F(x,q or 1) for x in row])
    return out


def samples(flip):
    # 6 + 4 + 4 + 1 + 1 + 1 minors in each of 24 settings.
    for m,n,r in [(1,1,4),(1,2,4),(2,1,4),(2,2,4),(1,1,2),(1,2,3)]:
        for t in range(24):
            v = [1+(t+2*i+i*t)%7 for i in range(r)]
            q = dot(v,v)
            Z = [[(q*(i==j)-2*v[i]*v[j])*(5,9,16,35)[(t+i)%4]
                  for j in range(r)] for i in range(m+n)]
            A, Bt = Z[:m], Z[m:]
            B = tr(Bt)
            E = [[(-1)**(t+i)*int(i==j) for j in range(n)] for i in range(m)]
            G, J = mul(E,Bt), mul(tr(E),A)
            h = 12*q
            S, U = normalize(G,h), normalize(J,h)
            for I in combinations(range(r),m+n):
                for H in (0,h):
                    direction = normalize(G,H)+normalize(J,H)
                    value = sum(det(project(Z[:i]+[row]+Z[i+1:],I))
                                for i,row in enumerate(direction))
                    if H == 0:
                        exact = value
                check("minors", exact+flip == 0 and value+flip == 0)
            if m == n == 1 and r == 4:
                a,b,c,d,e,f = [det(project(Z,I)) for I in combinations(range(4),2)]
                check("Plucker", a*f-b*e+c*d+flip == 0)
            C, W = mul(tr(A),A), mul(B,Bt)
            D, V = add(C,W,-1), add(C,W)
            check("Gram", sq(V) == sq(D)+4*sq(mul(A,B))+flip and
                  (sq(A)+sq(B))**2 <= r*sq(V))
            w = ip(G,S)+ip(J,U)
            for M,T in ((G,S),(J,U)):
                R = add(M,T,-h)
                R[0][0] += flip*(1+2*ip(M,T))
                check("remainder", sq(R) <= ip(M,T)**2 and
                      mul(tr(A),G) == mul(tr(J),Bt))
            def delta(X,Y):
                L = add(mul(tr(Bt),Y),mul(tr(A),X),-1)
                return add(L,tr(L))
            derivative = delta(S,U)
            check("variation", h*h*sq(derivative) <= 4*(sq(A)+sq(Bt))*w*w and
                  sq(add(delta(add(G,S,-h),add(J,U,-h)),derivative,h)) + flip == 0)


def limits(flip):
    # m=2, n=1, r=3. G is rank one in a 2 by 3 space.
    A, B = [[1,0,0],[0,1,0]], [[1],[0],[0]]
    for k,h,j in product((1,2,5),(0,1,12),(1,2,4,8,16,32,64)):
        t = 10**j
        At,Bt = [[t*x for x in v] for v in A], [[t*x for x in v] for v in B]
        E = add(mul(At,Bt),[[0],[k]],-1)
        for X in (mul(E,tr(Bt)), mul(tr(E),At)):
            # X is supported on a single row or column. The limit is e1 e1^T.
            # ||X/sqrt(a) - limit||^2 <= (k^2+1)/t^4 by squaring a positive RHS.
            a = sq(X)+h*h
            rhs = (sq(X)+a)*t**4 - (k*k+1)*a
            check("limit", sq(X) == t**6+k*k*t*t and X[0][0] == t**3 and
                  rhs > 0 and rhs**2 <= 4*(X[0][0]*(1-flip))**2*a*t**8)
    for h in (0,1,12):
        t = 100
        check("rank drop", 4*t*t > (t*t+h*h)*(1+4*flip))


def critical(flip):
    # Y=diag(lam,mu), width one. Include each type of deficient factor.
    for a,b,mu in product(range(5),range(5),range(6)):
        A,B = [[a],[0]], [[b,0]]
        E = add(mul(A,B),[[a*b,0],[0,mu]],-1)
        def form(p,s):
            P,R = [[0],[p]], [[0,s]]
            return sq(add(mul(P,B),mul(A,R))) + 2*ip(E,mul(P,R))
        if mu <= a*b:
            ok = sq(E) == min(mu,a*b)**2
        elif a*b:
            ok = form(F(1,b),F(1,a)) < 0
        elif a == 0:
            ok = form(F(mu,b*b+1),1) < 0
        else:
            ok = form(1,F(mu,a*a+1)) < 0
        check("critical", ok and sq(mul(E,tr(B)))+sq(mul(tr(A),E))+flip == 0)


def integrity(flip):
    files = {"CITATION.cff","SUMMARY_KO.md","LICENSE","MANUSCRIPT.md","MANUSCRIPT.pdf","MANUSCRIPT.tex","README.md","verify.py"}
    entries = ROOT.joinpath("SHA256SUMS.txt").read_text("utf8").splitlines()
    pairs = [line.split("  ",1) for line in entries if not line.startswith("#")]
    check("hashes", len(pairs)==len(files) and {n for _,n in pairs}==files and
          {p.name for p in ROOT.iterdir()
           if not (p.name == ".git" and p.is_dir())
           and not (p.name == ".gitattributes" and p.is_file())}==files|{"SHA256SUMS.txt"})
    for digest,name in pairs:
        if name in files:
            data = ROOT.joinpath(name).read_bytes()+b"x"*flip
            check("hashes", sha256(data).hexdigest()==digest)
    pdf = ROOT.joinpath("MANUSCRIPT.pdf").read_bytes()
    tail = re.search(rb"startxref\s+(\d+)\s+%%EOF\s*$",pdf)
    streams = [pdf]
    for m in re.finditer(rb"(?<!end)stream\r?\n",pdf):
        try:
            streams.append(zlib.decompress(pdf[m.end():]))
        except zlib.error:
            pass
    check("PDF", pdf.startswith(b"%PDF-") and tail and len(streams)>1 and
          re.match(rb"(?:xref|\d+\s+\d+\s+obj)",pdf[int(tail[1])*(1-flip):]))
    names = re.sub(rb"#([0-9a-fA-F]{2})",lambda m: bytes([int(m[1],16)]),
                   b"\n".join(streams)+b"/JavaScript"*flip)
    check("JS", not re.search(rb"/(?:JavaScript|JS)\b",names))
    tree = ast.parse(Path(__file__).read_text("utf8"))
    count = sum(isinstance(x,ast.Div) or
                (isinstance(x,ast.Constant) and isinstance(x.value,(float,complex)))
                for x in ast.walk(tree))
    print("FloatOps=",count,sep="")
    check("arithmetic", count+flip == 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--force-fail",action="store_true")
    flip = int(parser.parse_args().force_fail)
    for run in (algebra,samples,limits,critical,integrity):
        run(flip)
    for name,(total,bad) in stats.items():
        print(name,total,"BAD",bad)
    errors = sum(b for _,b in stats.values())
    print("BAD=",errors,sep="")
    if flip and any(b==0 for _,b in stats.values()):
        raise SystemExit(2)
    raise SystemExit(int(errors>0))
