"""Drawings for 'From a ripple to a cell'. Each function returns the inside of a 360 x 200 svg."""
import math, random
import numpy as np

INK, PAPER, WHITE = "#13202B", "#F7F9FB", "#FFFFFF"
UP, DN, EL = "#F28C28", "#2B62C4", "#FFD447"
PT, NT = "#FFE3C4", "#D9E5FB"                # proton and neutron tints
GREY, MID, SOFT, HAIR = "#46586A", "#7F93A5", "#C5D0DA", "#E3E9EF"
LIGHT, LIFE, LIFET = "#FFF1BD", "#1F8A5B", "#CDEBDD"
FT = "font-family=\"'Barlow Condensed','Arial Narrow',sans-serif\""
f = lambda v: ("%.1f" % v).rstrip("0").rstrip(".")


def circ(x, y, r, fill=WHITE, sw=2.0, stroke=INK, extra=""):
    s = f' stroke="{stroke}" stroke-width="{f(sw)}"' if sw else ""
    return f'<circle cx="{f(x)}" cy="{f(y)}" r="{f(r)}" fill="{fill}"{s}{extra}></circle>'


def line(x1, y1, x2, y2, sw=2.0, stroke=INK, extra=""):
    return f'<path d="M{f(x1)} {f(y1)}L{f(x2)} {f(y2)}" fill="none" stroke="{stroke}" stroke-width="{f(sw)}" stroke-linecap="round"{extra}></path>'


def path(d, sw=2.0, stroke=INK, fill="none", extra=""):
    return f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{f(sw)}" stroke-linecap="round" stroke-linejoin="round"{extra}></path>'


def text(x, y, s, size=17, fill=INK, anchor="middle", weight=600):
    return f'<text x="{f(x)}" y="{f(y)}" {FT} font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{s}</text>'


def label(x, y, s, size=19, anchor="middle"):
    return f'<text x="{f(x)}" y="{f(y)}" {FT} font-size="{size}" font-weight="600" fill="{INK}" text-anchor="{anchor}" stroke="{PAPER}" stroke-width="6" stroke-linejoin="round" paint-order="stroke">{s}</text>'


def dots(pts, d, color, whole=False):
    g = (lambda v: str(round(v))) if whole else f
    return f'<path d="{"".join(f"M{g(x)} {g(y)}h0" for x, y in pts)}" fill="none" stroke="{color}" stroke-width="{f(d)}" stroke-linecap="round"></path>'


def quark(x, y, r, t, sw=None):
    sw = sw if sw is not None else max(1.0, min(2.2, r*0.16))
    s = circ(x, y, r, UP if t == "u" else DN, sw)
    if r >= 9:                                 # a second cue besides colour
        k = r*0.42
        s += (f'<path d="M{f(x)} {f(y-k)}L{f(x+k)} {f(y+k*0.75)}H{f(x-k)}Z" fill="{INK}"></path>' if t == "u"
              else f'<path d="M{f(x)} {f(y+k)}L{f(x+k)} {f(y-k*0.75)}H{f(x-k)}Z" fill="{WHITE}"></path>')
    return s


def electron(x, y, r=6.5):
    return circ(x, y, r, EL, max(1.2, r*0.28))


def coil(x1, y1, x2, y2, n=4, a=3.6, sw=1.8):
    L = math.hypot(x2-x1, y2-y1); ux, uy = (x2-x1)/L, (y2-y1)/L
    p = []
    N = n*14
    for i in range(N+1):
        t = i/N; th = 2*math.pi*n*t
        s = t*L + a*0.9*(1-math.cos(th)); w = a*math.sin(th)
        s = s*L/(L+0.0001)
        p.append((x1+ux*s-uy*w, y1+uy*s+ux*w))
    return path("M" + "L".join(f"{f(x)} {f(y)}" for x, y in p), sw)


def nucleon(x, y, r, kind, rot=None, springs=False):
    rot = -math.pi/2 if rot is None else rot
    types = ("d", "u", "u") if kind == "p" else ("u", "d", "d")
    s = circ(x, y, r, PT if kind == "p" else NT, max(1.0, min(2.4, r*0.09)))
    k = r*0.48
    c = [(x+k*math.cos(rot+i*2*math.pi/3), y+k*math.sin(rot+i*2*math.pi/3)) for i in range(3)]
    if springs:
        for i in range(3):
            (ax, ay), (bx, by) = c[i], c[(i+1) % 3]
            s += coil(ax, ay, bx, by)
    qr = r*0.27
    for (qx, qy), t in zip(c, types):
        s += quark(qx, qy, qr, t, sw=max(0.6, qr*0.2))
    return s


def pack(n, seed=3, steps=900):
    """n touching balls of radius 1, pulled into one lump"""
    rng = np.random.default_rng(seed)
    p = rng.normal(size=(n, 3))*n**(1/3)
    for k in range(steps):
        d = p[:, None]-p[None]
        r = np.linalg.norm(d, axis=2)+np.eye(n)
        push = np.where(r < 2.0, (2.0-r)/r, 0.0)
        np.fill_diagonal(push, 0)
        p += 0.42*(d*push[..., None]).sum(1) - 0.012*p*(1-k/steps*0.6)
    return p-p.mean(0)


def nucleus(cx, cy, Z, A, r, seed=3, detail=True):
    p = pack(A, seed)
    rng = random.Random(seed)
    kinds = ["p"]*Z+["n"]*(A-Z); rng.shuffle(kinds)
    order = np.argsort(p[:, 2]); s = ""; shown = 0
    for i in order:
        x, y, z = p[i]
        front = [q for j, q in enumerate(p) if q[2] > z and math.hypot(q[0]-x, q[1]-y) < 2]
        vis = 0
        for a in range(12):
            for rad in (0.35, 0.85):
                px, py = x+rad*math.cos(a*math.pi/6), y+rad*math.sin(a*math.pi/6)
                if all(math.hypot(q[0]-px, q[1]-py) > 1 for q in front):
                    vis += 1
        if vis < 2:
            continue
        shown += 1
        X, Y = cx+x*r, cy+y*r
        if detail:
            s += nucleon(X, Y, r, kinds[i], rot=rng.random()*6.28)
        else:
            s += circ(X, Y, r, PT if kinds[i] == "p" else NT, 1.0)
            rot = rng.random()*6.28; k = r*0.46
            c = [(X+k*math.cos(rot+j*2.0944), Y+k*math.sin(rot+j*2.0944)) for j in range(3)]
            one, two = (DN, UP) if kinds[i] == "p" else (UP, DN)
            s += dots(c[:1], r*0.5, one)+dots(c[1:], r*0.5, two)
    return s


def callout(items, x=6, y=6, h=52, pad=11):
    """the 'parts you need' box: items = [(count label, width, drawing fn at (cx, cy))]"""
    w = pad; body = ""
    for lab, wid, fn in items:
        tw = 9.2*len(lab)+3
        body += text(x+w, y+h/2+7, lab, 21, anchor="start", weight=700)
        w += tw
        body += fn(x+w+wid/2, y+h/2)
        w += wid+pad
    return f'<rect x="{x}" y="{y}" width="{f(w)}" height="{h}" rx="9" fill="{WHITE}" stroke="{INK}" stroke-width="2"></rect>'+body, x+w


def tag(s, x=6, y=6, h=40):
    w = 7.7*len(s)+23
    return f'<rect x="{x}" y="{y}" width="{f(w)}" height="{h}" rx="9" fill="{WHITE}" stroke="{INK}" stroke-width="2"></rect>'+text(x+11, y+h/2+7, s, 21, anchor="start", weight=700)


# ---------------------------------------------------------------- lattice steps
def lattice(W, H, step=15, ripple=0.0, r0=2.1, seed=1, cx=None, cy=None):
    cx = W/2 if cx is None else cx; cy = H/2 if cy is None else cy
    groups = {}
    keys = [UP, DN, EL]
    nx, ny = int(W//step), int(H//step)
    ox, oy = (W-(nx-1)*step)/2, (H-(ny-1)*step)/2
    for j in range(ny):
        for i in range(nx):
            x, y = ox+i*step, oy+j*step
            d = math.hypot(x-cx, y-cy)+1e-6
            size = 1
            if ripple:
                fade = math.exp(-d/170)
                a = ripple*fade*math.sin(d/7.6)
                x, y = x+a*(x-cx)/d, y+a*(y-cy)/d
                size = 3 if math.sin(d/7.6+1.57)*fade < -0.22 else 0 if math.sin(d/7.6+1.57)*fade > 0.22 else 1
            groups.setdefault((keys[(i+2*j) % 3], size), []).append((x, y))
    out = ""
    for (k, size), pts in sorted(groups.items(), key=lambda g: g[0][1]):
        r = r0*{0: 0.72, 1: 1.0, 3: 1.5}[size]
        out += dots(pts, r*2+1.6, INK)+dots(pts, r*2-0.4, k)
    return out


def s1():
    return lattice(360, 200, 12, ripple=8.6, r0=1.9, cx=180, cy=100)


def s2():
    rng = random.Random(11); s = ""
    pts = []
    while len(pts) < 40:
        x, y = rng.uniform(16, 344), rng.uniform(16, 184)
        if all(math.hypot(x-a, y-b) > 29 for a, b in pts):
            pts.append((x, y))
        if len(pts) > 33 and rng.random() < 0.02:
            break
    for i, (x, y) in enumerate(pts):
        a = rng.random()*6.28; t = i % 3
        r = 12 if t < 2 else 6.5
        while not (3 < x-math.cos(a)*(r+13) < 357 and 3 < y-math.sin(a)*(r+13) < 197):   # keep the trail inside the frame
            a = rng.random()*6.28
        for k in (-0.28, 0, 0.28):
            q0, q1 = r+4, r+(11 if k == 0 else 8.5)
            s += line(x-math.cos(a+k)*q0, y-math.sin(a+k)*q0, x-math.cos(a+k)*q1, y-math.sin(a+k)*q1, 1.5, MID)
        s += quark(x, y, 11.5, "u") if t == 0 else quark(x, y, 11.5, "d") if t == 1 else electron(x, y)
    return s


def s3():
    box, _ = callout([("3×", 46, lambda x, y: quark(x-13, y, 10.5, "u")+quark(x+13, y, 10.5, "d"))])
    return box+nucleon(154, 112, 58, "p", springs=True)+nucleon(290, 112, 58, "n", springs=True) + \
        text(154, 194, "Proton", 19)+text(290, 194, "Neutron", 19)


def s4():
    box, _ = callout([("2×", 36, lambda x, y: nucleon(x, y, 18, "p")), ("2×", 36, lambda x, y: nucleon(x, y, 18, "n"))])
    c = nucleon(214, 57, 44, "n", rot=0.4)+nucleon(282, 74, 44, "p", rot=1.2)+nucleon(190, 124, 44, "p", rot=2.2)+nucleon(256, 142, 44, "n", rot=-0.9)
    return box+c


def cloud(cx, cy, R, n, seed):
    rng = random.Random(seed); p = []
    while len(p) < n:
        a, q = rng.random()*6.283, abs(rng.gauss(0, 0.46))
        if q < 1:
            p.append((cx+R*q*math.cos(a), cy+R*q*math.sin(a)))
    return dots(p, 2.2, "#A9B9C7", True)


def s5():
    hen = lambda x, y, r: "".join(nucleon(x+dx*r, y+dy*r, r, k, rot=q) for dx, dy, k, q in ((-.75, -.7, "n", .4), (.8, -.45, "p", 1.2), (-.9, .75, "p", 2.2), (.6, .95, "n", -.9)))
    box, _ = callout([("1×", 32, lambda x, y: hen(x, y, 9)), ("2×", 15, lambda x, y: electron(x, y))])
    s = cloud(150, 112, 92, 620, 5)+hen(150, 112, 12)+electron(103, 92, 8)+electron(192, 152, 8)
    s += cloud(292, 112, 66, 360, 9)+nucleon(292, 112, 12, "p")+electron(318, 82, 8)
    return s+box+label(150, 194, "Helium")+label(292, 194, "Hydrogen")


def s6():
    rng = random.Random(4); p = []
    cx, cy = 204, 104
    while len(p) < 900:
        a = rng.random()*6.283; q = 62+abs(rng.gauss(0, 52))
        arm = 0.5+0.5*math.cos(2*a-q/17)
        x, y = cx+q*1.35*math.cos(a), cy+q*0.86*math.sin(a)
        if 4 < x < 356 and 4 < y < 196 and rng.random() < 0.25+0.75*arm and not (x < 118 and y < 66):
            p.append((x, y))
    s = dots(p[::2], 2.6, SOFT, True)+dots(p[1::2], 2.0, MID, True)
    for i in range(16):
        a = i*math.pi/8; r1, r2 = 56, 67 if i % 2 else 73
        s += line(cx+r1*math.cos(a), cy+r1*math.sin(a), cx+r2*math.cos(a), cy+r2*math.sin(a), 3)
    s += circ(cx, cy, 48, LIGHT, 3)
    hyd = lambda x, y: nucleon(x, y, 7.5, "p", rot=rng.random()*6)
    for x, y in ((-22, -14), (-6, -28), (18, -20), (26, 4), (-30, 8), (12, 24), (-10, 27)):
        s += hyd(cx+x, cy+y)
    hen = "".join(nucleon(cx-2+dx*7.5, cy+2+dy*7.5, 7.5, k, rot=q) for dx, dy, k, q in ((-.75, -.7, "n", .4), (.8, -.45, "p", 1.2), (-.9, .75, "p", 2.2), (.6, .95, "n", -.9)))
    box = tag("Gas + gravity")
    return s+hen+box


def s7():
    he = lambda x, y: "".join(nucleon(x+dx*9, y+dy*9, 9, k, rot=q) for dx, dy, k, q in ((-.75, -.7, "n", .4), (.8, -.45, "p", 1.2), (-.9, .75, "p", 2.2), (.6, .95, "n", -.9)))
    box, _ = callout([("3×", 32, he)])
    s = nucleus(72, 118, 6, 12, 17, seed=8)
    cx, cy = 232, 90
    for r, col in ((86, WHITE), (72, "#EEF3F7"), (59, "#DCE5ED"), (46, SOFT), (33, "#9DB0C0"), (20, GREY)):
        s += circ(cx, cy, r, col, 2)
    s += text(cx, cy+7, "Fe", 20, WHITE, weight=700)
    for mid, dy, lab in ((79, -66, "H"), (65.5, -41, "He"), (52.5, -16, "C"), (39.5, 9, "O"), (26.5, 24, "Si")):
        px, py = cx+math.sqrt(mid*mid-dy*dy), cy+dy
        ly = {"Si": 34}.get(lab, dy)+cy
        s += path(f"M{f(px)} {f(py)}L{f(322 if ly == py else 300)} {f(ly)}"+("" if ly == py else f"H322"), 1.8)+circ(px, py, 2.6, INK, 0)
        s += text(328, ly+7, lab, 20, anchor="start", weight=700)
    return box+s+text(72, 195, "Carbon", 19)+text(cx, 195, "A big star, cut open", 19)


def s8():
    box, _ = callout([("1×", 30, lambda x, y: nucleus(x, y, 6, 12, 6.4, seed=8)), ("100+", 24, lambda x, y: nucleon(x, y, 12, "n"))])
    s = ""
    for k in range(3):                         # in-spiral wake of two neutron stars
        for sgn in (0, math.pi):
            p = []
            for i in range(40):
                th = sgn+i*0.075+0.2; q = 30+i*0.62+k*6
                p.append((78+q*math.cos(th), 124+q*0.72*math.sin(th)))
            s += path("M"+"L".join(f"{f(x)} {f(y)}" for x, y in p), 1.6, MID if k else INK)
    s += circ(58, 118, 21, INK, 0)+circ(98, 130, 21, INK, 0)
    s += path("M46 110a16 16 0 0 1 9-7", 2.4, WHITE)+path("M86 122a16 16 0 0 1 9-7", 2.4, WHITE)
    return box+s+nucleus(258, 88, 92, 238, 10.7, seed=21, detail=False)+text(78, 195, "Neutron stars", 19)+text(258, 195, "Uranium", 19)


def s9():
    rng = random.Random(9)
    tiles = "".join("" for _ in ())
    s = ""
    # the disc the planets grow from, seen at a slant around the Sun
    cx, cy = 92, 122
    p = []
    while len(p) < 520:
        a = rng.random()*6.283; q = rng.uniform(78, 290)
        x, y = cx+q*math.cos(a), cy+q*0.42*math.sin(a)
        if 4 < x < 356 and 70 < y < 196 and math.hypot(x-cx, y-cy) > 62 and math.hypot(x-270, y-113) > 71:
            p.append((x, y))
    s += dots(p[::2], 2.6, SOFT, True)+dots(p[1::2], 2.0, MID, True)
    for i in range(18):
        a = i*math.pi/9; r1, r2 = 52, 60 if i % 2 else 66
        s += line(cx+r1*math.cos(a), cy+r1*math.sin(a), cx+r2*math.cos(a), cy+r2*math.sin(a), 3)
    s += circ(cx, cy, 44, LIGHT, 3)+text(cx, cy+7, "Sun", 21, weight=700)
    ex, ey, R = 270, 113, 61
    s += circ(ex, ey, R, "#DCE5ED", 0)
    s += f'<clipPath id="CLIP9"><circle cx="{ex}" cy="{ey}" r="{R}"></circle></clipPath><g clip-path="url(#CLIP9)">'
    s += path(f"M{ex-70} {ey-22}C{ex-52} {ey-44} {ex-30} {ey-30} {ex-18} {ey-40}S{ex+4} {ey-62} {ex+18} {ey-50}S{ex+2} {ey-18} {ex-14} {ey-10}S{ex-46} {ey+8} {ex-70} {ey+2}Z", 2, fill=MID)
    s += path(f"M{ex+10} {ey+8}C{ex+26} {ey-6} {ex+48} {ey-10} {ex+70} {ey-4}V{ey+40}C{ex+50} {ey+50} {ex+36} {ey+34} {ex+22} {ey+36}S{ex-2} {ey+22} {ex+10} {ey+8}Z", 2, fill=MID)
    s += path(f"M{ex-34} {ey+44}C{ex-22} {ey+34} {ex-6} {ey+40} {ex+2} {ey+50}S{ex-24} {ey+66} {ex-34} {ey+44}Z", 2, fill=MID)
    for (x, y) in ((-46, 24), (-26, 18), (-30, 34), (38, -34), (52, -26), (30, 58)):
        s += path(f"M{ex+x-9} {ey+y}q4.5 -5 9 0t9 0", 1.8, WHITE)
    s += "</g>"+circ(ex, ey, R, "none", 3)+label(ex, 194, "Earth")
    names = ["H", "He", "C", "N", "O", "P", "Si", "Fe", "U"]
    x = 6
    for n in names:
        s += f'<rect x="{x}" y="6" width="33" height="33" rx="5" fill="{WHITE}" stroke="{INK}" stroke-width="2"></rect>'+text(x+16.5, 29, n, 19, weight=700)
        x += 38
    return s


def amp():
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdDepictor
    rdDepictor.SetPreferCoordGen(True)
    m = Chem.AddHs(Chem.MolFromSmiles("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)O)C(O)C1O"))
    rdDepictor.Compute2DCoords(m)
    return m, m.GetConformer().GetPositions()


def s10():
    from rdkit import Chem
    m, p = amp()
    xy0 = p[:, :2]-p[:, :2].mean(0)
    rad = np.array([4.6 if at.GetSymbol() == "H" else 10 for at in m.GetAtoms()])
    best = (0, None)
    BX, BY = 204, 58                                         # the parts box to stay clear of
    for flip in (1, -1):
        for deg in range(0, 360, 5):
            t = math.radians(deg); Rm = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
            q = (xy0*[flip, 1])@Rm.T
            for k in np.arange(16, 34, 0.5):
                z = q*k
                lo, hi = (z-rad[:, None]).min(0), (z+rad[:, None]).max(0)
                if hi[0]-lo[0] > 340 or hi[1]-lo[1] > 186:
                    break
                ok = None
                for ox in np.linspace(10-lo[0], 350-hi[0], 9):
                    for oy in np.linspace(7-lo[1], 193-hi[1], 9):
                        w = z+[ox, oy]
                        if not ((w[:, 0]-rad < BX+4) & (w[:, 1]-rad < BY+3)).any():
                            ok = w
                if ok is not None and k > best[0]:
                    best = (k, ok)
    xy = best[1]
    s = ""
    ring = m.GetRingInfo().AtomRings()
    sug = next(set(r) for r in ring if any(m.GetAtomWithIdx(i).GetSymbol() == "O" for i in r))
    base = set().union(*[set(r) for r in ring if set(r) != sug])
    P = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "P")
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        (x1, y1), (x2, y2) = xy[i], xy[j]
        hyd = "H" in (m.GetAtomWithIdx(i).GetSymbol(), m.GetAtomWithIdx(j).GetSymbol())
        if b.GetBondTypeAsDouble() == 2 and not hyd:
            L = math.hypot(x2-x1, y2-y1); nx, ny = -(y2-y1)/L*2.6, (x2-x1)/L*2.6
            s += line(x1+nx, y1+ny, x2+nx, y2+ny, 2.2)+line(x1-nx, y1-ny, x2-nx, y2-ny, 2.2)
        else:
            s += line(x1, y1, x2, y2, 1.8 if hyd else 2.8)
    look = {"C": (GREY, WHITE, 9.4), "N": (SOFT, INK, 9.8), "O": (WHITE, INK, 9.8), "P": (INK, WHITE, 11.5), "H": (WHITE, INK, 4.6)}
    for a in sorted(m.GetAtoms(), key=lambda a: a.GetSymbol() != "H"):
        e = a.GetSymbol(); fill, col, r = look[e]; x, y = xy[a.GetIdx()]
        s += circ(x, y, r, fill, 1.8 if e != "H" else 1.4)
        if e != "H":
            s += text(x, y+5, e, 14, col, weight=700)
    print("AMP scale", best[0], "P", xy[P].round(), "sugar", xy[list(sug)].mean(0).round(), "base", xy[list(base)].mean(0).round())
    def basei(x, y):
        h = [(x-9+10*math.cos(math.pi/6+i*math.pi/3), y+10*math.sin(math.pi/6+i*math.pi/3)) for i in range(6)]
        q = [(x-0.4, y-5), (x+8.6, y-8), (x+14, y), (x+8.6, y+8), (x-0.4, y+5)]
        return path("M"+"L".join(f"{f(a)} {f(b)}" for a, b in h)+"Z", 2.2, fill=SOFT)+path("M"+"L".join(f"{f(a)} {f(b)}" for a, b in q)+"Z", 2.2, fill=SOFT)
    def sugar(x, y):
        q = [(x+12*math.cos(-math.pi/2+i*2*math.pi/5), y+1+12*math.sin(-math.pi/2+i*2*math.pi/5)) for i in range(5)]
        return path("M"+"L".join(f"{f(a)} {f(b)}" for a, b in q)+"Z", 2.2, fill=WHITE)
    phos = lambda x, y: circ(x, y, 12, INK, 0)+text(x, y+6.5, "P", 18, WHITE, weight=700)
    box, right = callout([("1×", 40, basei), ("1×", 26, sugar), ("1×", 26, phos)], h=46)
    s += text(8, 192, "The letter A", 19, anchor="start")
    return s+box


def spline(p, closed=False):
    n = len(p); d = f"M{f(p[0][0])} {f(p[0][1])}"
    rngs = range(n if closed else n-1)
    g = lambda i: p[i % n] if closed else p[max(0, min(n-1, i))]
    for i in rngs:
        a, b, c, e = g(i-1), g(i), g(i+1), g(i+2)
        d += f"C{f(b[0]+(c[0]-a[0])/6)} {f(b[1]+(c[1]-a[1])/6)} {f(c[0]-(e[0]-b[0])/6)} {f(c[1]-(e[1]-b[1])/6)} {f(c[0])} {f(c[1])}"
    return d


def s11():
    # the working strand: 45 letters, folded with the pairs named for QT45 in the 2026 paper
    top, bot, y1, y2 = {}, {}, 84, 108
    x = {6: 148, 7: 162, 8: 176, 10: 204, 11: 218, 16: 242, 18: 270}
    pairs = {6: 41, 7: 40, 8: 39, 10: 36, 11: 35, 16: 34, 18: 30}
    pos = {}
    for i, j in pairs.items():
        pos[i], pos[j] = (x[i], y1), (x[i], y2)
    pos[9] = (190, y1-8); pos[38], pos[37] = (186, y2+9), (195, y2+9)
    for k, i in enumerate((12, 13, 14, 15)):                   # bulge
        a = math.pi+(k+1)*math.pi/5; pos[i] = (230+13*math.cos(a), y1-4+16*math.sin(a))
    pos[17] = (256, y1-7)
    for k, i in enumerate((33, 32, 31)):
        pos[i] = (249+k*7.5, y2+(8 if k != 1 else 13))
    for k, i in enumerate(range(19, 30)):                      # end loop
        a = -math.pi*0.66+(k+1)*(math.pi*1.32)/12*1.0
        a = -2.25+(k+0.5)*4.5/11
        pos[i] = (300+22*math.cos(a), 96+22*math.sin(a))
    for k, i in enumerate((5, 4, 3, 2, 1)):
        pos[i] = (136-k*12, y1-5-5*math.sin(k*0.9))
    for k, i in enumerate((42, 43, 44, 45)):
        pos[i] = (136-k*12, y2+5+5*math.sin(k*0.9))
    P = [pos[i] for i in range(1, 46)]
    s = path(spline(P), 5, SOFT)
    for i, j in pairs.items():
        s += line(*pos[i], *pos[j], 2.2)
    for q in P:
        s += circ(*q, 5.1, WHITE, 1.8)
    # below: a template being copied, three letters at a time
    yb = 180
    s += line(18, yb+9, 342, yb+9, 4, SOFT)
    for i in range(22):
        X = 24+i*15
        s += circ(X, yb+9, 5.1, WHITE, 1.8)
        if i < 12:
            s += line(X, yb+4, X, yb-4, 1.8)+circ(X, yb-9, 5.1, INK, 0)
    for b in range(4):
        s += line(24+b*45, yb-9, 54+b*45, yb-9, 4)
    for k, (dx, dy, rot) in enumerate(((226, 151, -0.35), (276, 144, 0.25), (324, 151, -0.15))):
        for t in (-1, 0, 1):
            s += circ(dx+t*14*math.cos(rot), dy+t*14*math.sin(rot), 5.1, INK, 0)
        s += line(dx-14*math.cos(rot), dy-14*math.sin(rot), dx+14*math.cos(rot), dy+14*math.sin(rot), 4)
    s += text(8, 102, "Copier", 19, anchor="start")+text(18, 150, "Copy, 3 letters at a time", 19, anchor="start")
    abc = lambda x, y: "".join(circ(x+d, y, 11, WHITE, 2.2)+text(x+d, y+6, l, 17, weight=700) for d, l in ((-39, "A"), (-13, "C"), (13, "G"), (39, "U")))
    box, _ = callout([("45×", 106, abc)], h=46)
    return box+s


def s12():
    rng = random.Random(12)
    cx, cy, R = 252, 100, 94
    s = circ(cx, cy, R-3, "#F1FAF5", 0)
    tails, outer, inner = "", [], []
    n = 100
    for i in range(n):
        a = i*2*math.pi/n
        co, si = math.cos(a), math.sin(a)
        outer.append((cx+R*co, cy+R*si)); inner.append((cx+(R-17)*co, cy+(R-17)*si))
        tails += f"M{f(cx+(R-3)*co)} {f(cy+(R-3)*si)}L{f(cx+(R-14)*co)} {f(cy+(R-14)*si)}"
    s += path(tails, 1.5, LIFE)+dots(outer, 6, LIFE)+dots(inner, 5, LIFE)
    g = []                                                     # the genes: one closed loop, folded over itself
    for i in range(220):
        t = i*2*math.pi/220
        g.append((cx+2+47*math.sin(3*t+0.5)+7*math.sin(7*t), cy-1+45*math.sin(4*t)+6*math.cos(9*t)))
    under, over = path(spline(g, True), 4.4, INK), path(spline(g, True), 1.6, WHITE)
    s += under+over
    used = []
    def free(d, tries=5000):
        for _ in range(tries):
            a, q = rng.random()*6.283, math.sqrt(rng.random())*(R-25)
            x, y = cx+q*math.cos(a), cy+q*math.sin(a)
            if all(math.hypot(x-u, y-v) > d+w+0.6 for u, v, w in used) and min(math.hypot(x-u, y-v) for u, v in g) > d+2:
                used.append((x, y, d)); return x, y
        return None
    ribs = [q for q in (free(5.4) for _ in range(30)) if q]
    for q in ribs:                                             # ribosomes: two lobes each
        s += circ(q[0], q[1]-1.8, 4.3, MID, 1.3)+circ(q[0], q[1]+3, 3.2, SOFT, 1.3)
    small = [q for q in (free(2.2) for _ in range(90)) if q]
    s += dots(small[::2], 4.2, GREY)+dots(small[1::2], 3.8, SOFT)
    for a in (0.55, 1.75, 3.35, 4.35, 5.6):                    # channels through the wall
        co, si = math.cos(a), math.sin(a)
        for k in (-1, 1):
            x0, y0 = cx+(R-20)*co-si*3.6*k, cy+(R-20)*si+co*3.6*k
            s += line(x0, y0, x0+23*co, y0+23*si, 5, INK)
    lab = lambda y, t: text(8, y, t, 19, anchor="start")
    s += lab(92, "Wall")+line(42, 86, 160, 86, 1.6)
    gx = min((q for q in g if abs(q[1]-112) < 5), key=lambda q: q[0])
    s += lab(122, "Genes")+line(52, 116, gx[0]-1, gx[1], 1.6)
    rib = min(ribs, key=lambda u: math.hypot(u[0]-196, u[1]-152))
    s += lab(152, "Protein")+lab(170, "makers")+line(62, 146, rib[0]-5, rib[1]+1, 1.6)
    chain = lambda x, y: line(x-15, y+3, x+15, y-3, 3.4, SOFT)+"".join(circ(x+d, y-d*0.2, 5, WHITE, 1.8) for d in (-15, -5, 5, 15))
    wall = lambda x, y: circ(x, y, 12, "#F1FAF5", 4.4, LIFE)
    box, _ = callout([("1×", 40, chain), ("1×", 28, wall)], h=46)
    return s+box


def s0(W=672, H=96, step=12):
    return lattice(W, H, step, ripple=0.0, r0=1.9)
