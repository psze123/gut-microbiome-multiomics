"""Native SVG artwork for the graphical abstract. Coordinates are in a 1200 × 675 viewBox."""
from io import BytesIO
from math import atan2, degrees, hypot, sin, sqrt
from pathlib import Path
import re
from xml.etree import ElementTree as ET

import pathops
import resvg_py
from fontTools.svgLib.path import parse_path
from fontTools.pens.svgPathPen import SVGPathPen
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

ASSETS = Path(__file__).with_name("bioart_assets")
INK = "#0F172A"
TEAL = "#0F766E"
MUTED = "#536877"
FAMILY = "Arial, Helvetica, Liberation Sans, DejaVu Sans, sans-serif"
LENS_RADIUS = 58
NICHE_DX = -13
# Horizontal offsets maintaining visual clearance between colon, scapula, and histology lens.
SHOULDER_DX = -9
HISTOLOGY_DX = -11


# Some SVG readers support solid presentation attributes but ignore SVG paint
# servers. Give each gradient a native fallback and apply the gradient via CSS.
FALLBACK = {"colon-focus":"none","niche-focus":"none","stem-fade":"none","vessel-origin-fade":"none",
            "lumen":"#FBF0E2","microbe":"#85B8AA","plasma":"#F7D7CE","rbc":"#D7897E",
            "bursa":"#FBEAE6","tendon":"#D3E5DF"}


def element(parent, tag, **attrs):
    fill = attrs.get("fill", "")
    if fill.startswith("url(#"):
        paint = fill[5:-1]
        attrs.update({"fill": FALLBACK[paint], "class": f"paint-{paint}"})
    return ET.SubElement(parent, tag, {k.replace("_", "-"): str(v) for k, v in attrs.items()})


def path(parent, d, fill="none", stroke="none", width=1, **attrs):
    return element(parent, "path", d=d, fill=fill, stroke=stroke, stroke_width=width, **attrs)


def ellipse(parent, x, y, rx, ry, fill, **attrs):
    return element(parent, "ellipse", cx=x, cy=y, rx=rx, ry=ry, fill=fill, **attrs)


def circle(parent, x, y, radius, fill, **attrs):
    return element(parent, "circle", cx=x, cy=y, r=radius, fill=fill, **attrs)


def group(parent, **attrs):
    return element(parent, "g", **attrs)


def label(parent, x, y, words, size=14, color=INK, **attrs):
    t = element(parent, "text", x=x, y=y, font_family=FAMILY, font_size=size, fill=color, **attrs)
    if isinstance(words, str):
        t.text = words
    else:
        for value, style in words:
            element(t, "tspan", **style).text = value
    return t


def gradient(defs, name, kind, stops, **attrs):
    g = element(defs, kind, id=name, **attrs)
    for offset, color, alpha in stops:
        element(g, "stop", offset=offset, stop_color=color, stop_opacity=alpha)


def paints(defs):
    element(defs,"style",type="text/css").text="\n".join(
        f'.paint-{k}{{fill:url(#{k})}}' for k in FALLBACK)
    for name, tint in [("colon-focus", "#FFF4F1"), ("niche-focus", "#F0FAF8")]:
        gradient(defs, name, "radialGradient", [(0, tint, 1), (.48, tint, .85), (1, "#FFFFFF", 0)])
    for name, stops in [
        ("lumen", [(0, "#FDF6EF"), (.72, "#F9EEE0"), (1, "#F7DECE")]),
        ("microbe", [(0, "#C0E0D7"), (.27, "#95C7B9"), (.70, "#4A8F82"), (1, "#336F66")]),
        ("bursa", [(0, "#FFF7F1"), (.60, "#FBEAE6"), (1, "#F3CEC6")]),
        ("tendon", [(0, "#E2ECE6"), (.5, "#D1E4DE"), (1, "#BFD8D7")]),
    ]:
        gradient(defs, name, "linearGradient", [(k, c, 1) for k, c in stops], x1="0%", y1="0%", x2="0%", y2="100%")
    # Both visible portions of the same vessel use one continuous color field,
    # with a soft alpha fade-in where the vessel emerges from behind the colon.
    gradient(defs, "plasma", "linearGradient", [(0, "#E6A79E", 1), (.16, "#F4CFC6", 1),
             (.53, "#FDEAE1", 1), (.82, "#F6D1C7", 1), (1, "#DC978D", 1)],
             gradientUnits="userSpaceOnUse", x1=0, y1=223, x2=0, y2=550)
    gradient(defs, "vessel-origin-fade", "linearGradient", [(0, "#FFFFFF", .92), (.55, "#FFFFFF", .35), (1, "#FFFFFF", 0)],
             gradientUnits="userSpaceOnUse", x1=196, y1=414, x2=212, y2=474)
    gradient(defs, "rbc", "radialGradient", [(0, "#A54F48", 1), (.40, "#C46B60", 1),
             (.7, "#ECA594", 1), (1, "#BB6257", 1)], cx="43%", cy="38%", r="68%")
    for name, color in [("bone", "#E7E0D3"), ("cortex", "#8C7A6B"),
                        ("endosteum", "#D6CCBC"), ("bone-light", "#F6F2E9")]:
        gradient(defs, name, "linearGradient", [(0, color, 1), (1, "#FFFFFF", 1)],
                 gradientUnits="userSpaceOnUse", x1=0, y1=383, x2=0, y2=425)


def organ(parent, defs):
    """Use the original compound silhouettes; the recessed layer supplies all shared outlines."""
    color = ET.parse(ASSETS / "HumanDigestiveTract0001.svg")
    grey = ET.parse(ASSETS / "HumanDigestiveTract0001-grey.svg")
    layer = color.find(".//*[@id='Layer_1']")
    gray_layer = grey.find(".//*[@id='Layer_1']")
    inner = layer[1][0]
    outer_group = group(parent, id="digestive-tract", transform="translate(-66 112) scale(.85)")
    # MuPDF's direct SVG reader ignores some clipPath constructs. Intersect
    # the original Bézier contours once, preserving their editable curves.
    def geometry(d):
        shape = pathops.Path()
        parse_path(d, shape.getPen())
        return shape

    def intersect(first, second):
        return pathops.op(first, second, pathops.PathOp.INTERSECTION)

    def trimmed(d, boundary, width=0):
        shape = geometry(d)
        if width:
            shape.stroke(width,pathops.LineCap.BUTT_CAP,pathops.LineJoin.MITER_JOIN,10)
        pen = SVGPathPen(None,precision=3)
        intersect(shape,boundary).draw(pen)
        return pen.getCommands()

    silhouette = geometry(color.find(".//{*}clipPath/{*}path").get("d"))
    outer_colon = geometry(inner[10][0].get("d"))
    colon_fill = intersect(silhouette,outer_colon)
    palette = {"cls-1": "#DDE3E8", "cls-2": "#CBD5DD", "cls-3": "#738693",
               "cls-5": "#9AAAB6", "cls-6": "#BBC7D1", "cls-7": "none",
               "cls-8": "none", "cls-9": "#B4C1CA", "cls-10": "#F5F7F9",
               "cls-11": "#7C8D9C", "cls-12": "#A7B5C0", "cls-16": "#CCD7DD"}
    for p in gray_layer.iterfind(".//{*}path"):
        cls = p.get("class")
        d=p.get("d")
        if p in list(gray_layer[1][0][10]):
            d=trimmed(d,silhouette)
        path(outer_group,d,palette[cls],"#8193A1" if cls=="cls-8" else "none",
             1.96 if cls=="cls-8" else 0,opacity=".30")
    shades = {"cls-16": "#EE9F92", "cls-5": "#D67A6D", "cls-14": "#FCE4DF",
              "cls-1": "#8B463E", "cls-4": "#8B463E"}
    colored=group(outer_group,id="highlighted-colon")
    for p in inner[10]:
        path(colored,trimmed(p.get("d"),colon_fill),shades[p.get("class")],opacity="1")
    for p in [inner[11],*list(layer)[2:]]:
        cls=p.get("class")
        d=trimmed(p.get("d"),outer_colon,1.96 if cls=="cls-4" else 0)
        if d:
            path(colored,d,shades[cls],opacity="1")
    # The source silhouette has scalloped walls but very few internal haustral
    # creases. Short tapered folds follow the ascending and descending limbs.
    for x,y,flip in [(112,231,1),(106,252,1),(102,276,1),(98,299,1),(97,321,1),
                     (102,344,1),(110,362,1),(359,230,-1),(359,251,-1),(359,273,-1),
                     (358,295,-1),(357,317,-1),(352,338,-1),(346,361,-1)]:
        fold=group(colored,transform=f"translate({x} {y}) scale({flip} 1)")
        local_colon=colon_fill.transform(scaleX=flip,translateX=-x*flip,translateY=-y)
        for d,tint in [("M-1 -1 C5 3 11 6 17 5 Q9 8 3 5Z","#CF8175"),
                       ("M1 5 Q7 10 14 9 Q8 11 3 9Z","#F7C7BB")]:
            path(fold,trimmed(d,local_colon),tint)
    for x,y in [(190,220),(217,225),(244,222),(271,216),(298,209),(322,201)]:
        path(colored,"M0 -6 Q3 0 1 7 Q-2 10 -4 10 Q0 6 0 3Z","#D98778",
             transform=f"translate({x} {y}) rotate(9)")
    gradient(defs, "stem-fade", "linearGradient", [(0, "#FFFFFF", 1), (1, "#FFFFFF", 0)],
             x1="0%", y1="0%", x2="0%", y2="100%")
    element(parent, "rect", x=120, y=97, width=49, height=47, fill="url(#stem-fade)")


def lumen(parent, taxa, arrow):
    x, y, r = 302, 294, LENS_RADIUS
    locator = (223, 350)
    for end in [(262, 250), (299, 352)]:
        path(parent, f"M{locator[0]+5} {locator[1]} L{end[0]} {end[1]}", stroke="#72A59C",
             width=.9, stroke_dasharray="3.1 3.4")
    circle(parent, *locator, 7.2, "none", stroke="#FFFFFF", stroke_width=3)
    circle(parent, *locator, 7.2, "none", stroke=TEAL, stroke_width=1.25)
    g = group(parent, id="colonic-lumen", transform=f"translate({x} {y})")
    circle(g, 0, 0, r, "url(#lumen)")
    # Crypt mouths descend from the luminal surface into the lamina propria.
    wall = ("M-54 20 Q-47 15 -40 20 C-36 23 -39 37 -33 39 "
            "C-24 42 -32 21 -24 17 Q-14 12 -9 17 C-5 21 -12 39 -4 43 "
            "C6 46 -4 20 6 16 Q15 11 21 16 C25 21 21 31 27 32 "
            "C35 34 27 17 35 13 Q44 8 56.2 14.2")
    path(g, wall + " A58 58 0 0 1 -54 20 Z", "#EBB9A7")
    path(g, wall, stroke="#A87468", width=5, stroke_linejoin="round")
    path(g, wall, stroke="#F8DCCD", width=3.2, stroke_linejoin="round")
    for xx, yy, angle in [(-48,21,-16),(-38,27,-25),(-33,37,40),(-27,26,17),
                           (-20,17,-13),(-13,17,12),(-7,27,-6),(-5,40,-20),(2,33,8),
                           (5,20,22),(13,15,-7),(21,19,-21),(26,29,-22),(31,23,12),
                           (37,13,19),(46,12,-8),(53,14,12)]:
        cell = group(g, transform=f"translate({xx} {yy}) rotate({angle})")
        ellipse(cell, 0, 1, 1.35, 2.3, "#84675E")
    for xx, yy in [(-45,21),(-17,17),(11,16),(41,13)]:
        path(g, "M-2 -1 Q-3 -5 0 -5 Q3 -5 2 -1 L1 2 L1 5 L-1 5 L-1 2Z",
             "#FFFAED", "#BEA497", .55, transform=f"translate({xx} {yy})")
    for xx, yy, angle, length in [(-28,-21,-31,21),(9,-34,17,17),(27,-8,-49,23),
                                   (-7,1,24,19),(36,2,19,11),(-39,1,-65,13)]:
        rod = group(g, transform=f"translate({xx} {yy}) rotate({angle})")
        element(rod, "rect", x=-length/2, y=-3.5, width=length, height=7, rx=3.5,
                fill="url(#microbe)", stroke="#36776D", stroke_width=.85)
        path(rod, f"M{-length/2+3} -1.4 q3 -1 6 -.35", stroke="#DBEDE3", width=.8, stroke_linecap="round")
    for xx, yy in [(-13,-35),(25,-24),(1,-14),(-39,-9),(-22,6),(16,2),(34,-30)]:
        circle(g, xx, yy, 1.05, "#BD9685")
    circle(g, 0, 0, r, "none", stroke="#608E87", stroke_width=1.35)
    label(parent, 314, 375, "Colonic lumen", 15.5, text_anchor="middle", font_weight="bold")
    label(parent, 314, 395, [(", ".join(taxa), {"font_style":"italic"}), ("\u00a0"+arrow, {"font_weight":"bold", "dx":"2"})],
          10.9, text_anchor="middle")


def bezier(t, a, b, c, d):
    s = 1-t
    return tuple(s**3*a[i]+3*s*s*t*b[i]+3*s*t*t*c[i]+t**3*d[i] for i in (0,1))


def vessel(parent, terminal=False):
    # At the shoulder the terminal arteriole is visible on the cut surface.
    g = group(parent, id="bursal-feeder" if terminal else "systemic-microvessel")
    # The first, tapered section emerges from behind the descending colon.
    curve = [(199,415), (210,466), (210,541), (280,541),
             (392,541), (428,460), (428,352),
             (428,314), (401,298), (401,272),
             (401,246), (397,224), (428,223)]
    # The feeder inherits the shoulder translation. Match its joint and
    # tangent while keeping the colonic origin and its fade in place.
    if not terminal:
        curve[5:] = [(x + SHOULDER_DX, y) for x, y in curve[5:]]
    top, bottom = [], []
    def section(q):
        part = min(3, int(q))
        t = q-part
        a,b,c,d = curve[part*3:part*3+4]
        x,y = bezier(t,a,b,c,d)
        vx,vy = (3*((1-t)**2*(b[i]-a[i])+2*t*(1-t)*(c[i]-b[i])+t*t*(d[i]-c[i])) for i in (0,1))
        if q <= 1:
            rad = 2 + 6.7*q*(2-q)
        else:
            rad = .8 + 7.9*((4-q)/3)**2
        return x,y,-vy/hypot(vx,vy)*rad,vx/hypot(vx,vy)*rad,degrees(atan2(vy,vx))
    def line(points):
        return "M" + " L".join(f"{x:.2f} {y:.2f}" for x,y in points)
    start, end = (100, 200) if terminal else (0, 100)
    for i in range(start, end+1):
        x,y,nx,ny,_ = section(i/50)
        top.append((x-nx,y-ny))
        bottom.append((x+nx,y+ny))
    path(g,line(top + bottom[::-1])+" Z","url(#plasma)")
    for edge in (top,bottom):
        path(g,line(edge),stroke="#CA938A",width=.7)
    for i,q in enumerate([.26,.52,.75,.98,1.18,1.39,1.62,1.87,2.15,2.48,2.84,3.21,3.63]):
        if (q >= 2) != terminal:
            continue
        x,y,nx,ny,angle=section(q)
        k = min(.88, hypot(nx,ny)/8.7)
        cell = group(g,transform=f"translate({x:.2f} {y+(-1)**i*k:.2f}) rotate({angle+(-1)**i*13:.2f}) scale({k:.3f})")
        ellipse(cell,0,0,6.2,3.2,"url(#rbc)",stroke="#B56C60",stroke_width=.6)
        path(cell,"M-3.7 .3 Q-.2 2.2 3.3 -.2",stroke="#BD786D",width=.68)
    for i in range(39):
        q=.15+i*.098
        if (q >= 2) != terminal:
            continue
        x,y,nx,ny,_=section(q)
        circle(g,x+(-1)**i*nx*.52,y+(-1)**i*ny*.52,min(1.15,hypot(nx,ny)*.22),
               "#B27763" if i%3 else "#4E9488")
    if not terminal:
        element(g, "rect", x=188, y=410, width=34, height=66, fill="url(#vessel-origin-fade)")


def shoulder(parent):
    g = group(parent, id="coronal-shoulder", stroke_linejoin="round", stroke_linecap="round")
    bone, light, shade, contour = "#E7E0D3", "#F6F2E9", "#D6CCBC", "#8C7A6B"

    # The shallow glenoid is the lateral end of a flat blade, with an open
    # inferior margin. Only the humerus continues into a descending shaft.
    blade = group(g, id="scapular-blade-and-glenoid")
    path(blade, "M366 258 Q388 260 403 257 C415 255 417 248 423 245 "
         "Q429 242 432 247 C431 257 427 266 428 277 Q428 292 434 301 "
         "Q433 307 427 305 C418 301 418 289 403 282 Q388 274 367 268 "
         "Q363 266 366 264 Q370 263 366 258Z", bone, contour, 1.15)
    path(blade, "M368 260 Q394 264 412 256 Q417 254 423 248 "
         "Q417 261 409 264 Q389 267 368 260Z", light)
    path(blade, "M369 267 Q402 273 415 279 Q422 283 423 291 L430 303 "
         "Q424 303 418 292 Q411 283 402 280Z", shade)
    path(blade, "M430 248 Q426 264 427 280 Q428 294 433 302 "
         "Q436 302 435 299 Q430 285 430 276 Q430 262 433 251 Q434 248 430 248Z",
         "#D5E6E5", "#7F9FA0", .75)

    humerus = group(g, id="humeral-head-and-shaft")
    outline = ("M439 260 C444 247 457 241 470 242 C483 242 487 249 492 253 "
               "Q496 256 498 252 C503 250 508 260 507 270 "
               "C507 284 497 296 494 309 C489 330 492 365 494 425 "
               "L459 425 C461 372 461 330 456 313 C453 303 443 300 438 288 "
               "C434 279 435 268 439 260Z")
    path(humerus, outline, bone, contour, 1.25,
         style="fill:url(#bone);stroke:url(#cortex)")
    path(humerus, "M438 271 C440 251 456 244 470 245 Q482 245 489 253 "
         "C477 248 468 246 459 251 Q445 255 438 271Z", light)
    path(humerus, "M499 255 Q506 259 505 270 C505 285 495 295 492 311 "
         "C489 332 491 380 493 425 H487 C488 382 484 333 488 309 "
         "C492 289 499 286 501 273 Q503 263 499 255Z",shade, style="fill:url(#endosteum)")
    path(humerus, "M454 302 Q462 309 465 324 C467 348 466 389 465 425 H460 "
         "C462 367 462 328 457 313Z", light, style="fill:url(#bone-light)")
    path(humerus, "M436.5 283.5 C432.2 266 440.3 250.3 454 244.5 "
         "C467 239 479 241 487 247 Q488 249 485.5 249.2 C471 241.7 459 245 450 251.5 "
         "C441 258 437.1 267.3 438.9 280 Q439.5 285.5 438 288 Q437 287 436.5 283.5Z",
         "#D5E6E5", "#7F9FA0", .8)
    path(humerus, "M440 289 Q445 298 457 302 Q466 305 472 301",
         stroke="#C5B8A8", width=.8)
    path(humerus, "M493 259 Q499 257 501 265 M496 263 Q499 262 501 267",
         stroke="#BFAD98", width=.85)
    # MuPDF's direct SVG reader uses the solid presentation paints above.
    # Supply its shaft fade as short vector bands. CSS-capable renderers
    # already paint the continuous native gradients and omit these bands.
    for y in range(383, 427):
        element(humerus, "rect", x=457, y=y, width=39, height=1.05, fill="#FFFFFF",
                fill_opacity=f"{min(1,(y-382)/42):.4f}", style="fill:none")

    muscle = group(g, id="supraspinatus-muscle-and-torn-tendon")
    path(muscle, "M365 255 C375 243 392 230 411 229 C421 228 429 230 438 230 "
         "L438 238 C426 240 418 247 404 252 C388 258 375 258 365 255Z",
         "#DF9F93", "#AE7168", 1)
    for d in ["M369 254 Q394 239 417 234", "M374 255 Q398 246 423 236",
              "M380 247 Q400 233 418 232", "M389 254 Q408 249 426 238"]:
        path(muscle, d, stroke="#C78074", width=.9)
    path(muscle, "M410 242 C425 232 432 230 445 229 C455 228 461 229 469 228 "
         "L466 231 L472 230 L467 233 L471 234 L467 235.5 L471 238 "
         "Q462 235.8 453 236 Q435 236 418 243 L422 239Z", "#BFD8D7", "#6D9795", .95)
    path(muscle, "M426 237 Q447 231 467 231 M435 236 Q452 233 466 234",
         stroke="#EFF6F3", width=.95)
    path(muscle, "M490 243 L495 245 L492 242 C497 243 501 247 503 253 "
         "L499 255 Q496 250 490 249 L494 248 L489.5 246.5 L494 247Z",
         "#BFD8D7", "#6D9795", .95)
    path(muscle, "M493 245 Q499 248 501 252", stroke="#EFF6F3", width=.85)

    vessel(g, terminal=True)
    roof = group(g, id="acromion-and-subacromial-bursa")
    path(roof, "M423 209 C433 199 453 192 470 193 C484 193 494 197 498 204 "
         "Q501 211 494 213 Q490 214 485 211 C469 204 445 208 430 214 "
         "Q423 217 421 214 Q420 212 423 209Z", bone, contour, 1.2)
    path(roof, "M425 210 Q445 194 470 195 Q487 194 495 203 "
         "C478 196 454 196 425 210Z", light)
    path(roof, "M431 212 Q458 200 482 206 Q490 209 496 209 "
         "Q494 213 488 210 Q464 201 431 212Z", shade)
    path(roof, "M425 223 C444 217 457 213 474 215 C483 216 490 219 495 224 "
         "Q497 227 494 228 C479 220 463 220 444 223 L429 226 Q425 226 425 223Z",
         "#F2B3A6", "#C85A53", .95)
    for d in ["M426 224 Q440 222 448 219.5 T469 218 Q480 218 491 223.5",
              "M444 220.5 Q447 217.8 452 217", "M460 217.7 Q464 220 471 219.5",
              "M476 219 Q480 217.6 484 219.3"]:
        path(roof, d, stroke="#C85A53", width=.8)


def niche(parent):
    cx, cy, r = 564 + HISTOLOGY_DX - NICHE_DX, 302, LENS_RADIUS
    macro_offset = SHOULDER_DX - NICHE_DX
    lx, ly = 474 + macro_offset, 234
    # The two sight lines meet the actual tangency points on the lens.
    dx, dy = lx-cx, ly-cy
    dist2 = dx*dx + dy*dy
    for side in (-1, 1):
        scale = side * r * sqrt(dist2-r*r) / dist2
        tx = cx + dx*r*r/dist2 - dy*scale
        ty = cy + dy*r*r/dist2 + dx*scale
        length = hypot(tx-lx, ty-ly)
        # Explicit dashes also survive MuPDF's SVG reader.
        dashes = []
        dist = 7.2
        while dist < length:
            for op, step in [("M", dist), ("L", min(dist+3.1, length))]:
                dashes.append(f"{op}{lx+step*(tx-lx)/length:.2f} {ly+step*(ty-ly)/length:.2f}")
            dist += 6.5
        path(parent, " ".join(dashes), stroke="#72A59C", width=.9)
    macro = group(parent, transform=f"translate({macro_offset} 0)")
    shoulder(macro)
    for color, width in [("#FFFFFF", 3), (TEAL, 1.25)]:
        circle(parent, lx, ly, 7.2, "none", stroke=color, stroke_width=width)
    label(macro, 451, 183, "Acromion", 11, "#64748B", text_anchor="middle")
    path(macro, "M453 186 L457 194.4", stroke="#64748B", width=.85)
    label(macro, 500, 153, "Supraspinatus tear", 12.5, MUTED)
    path(macro, "M500 158 L502 226 L485 233.2", stroke="#64748B", width=1.05,
         stroke_linejoin="round", stroke_linecap="round")
    circle(macro, 485, 233.2, 1.45, "#64748B")
    lens = group(parent, id="bursa-tendon-interface", transform=f"translate({cx} {cy})")
    circle(lens, 0, 0, r, "#F6FAF8")
    # Preserve the reviewed bursal histology at the new lens scale.
    g = group(lens, transform=f"scale({r/82:.8f})")
    r = 82
    def chord(y):
        return sqrt(r*r-y*y)
    # Tissue boundaries start/end exactly on the lens. Exterior circular arcs
    # close the two pieces; the central pale sinuous space is the synovial cleft.
    y = -4
    w = chord(y)
    lim = f"M{-w:.4f} {y} C-52 6 -37 -15 -13 -8 S29 2 51 -8 Q65 -15 {w:.4f} {y}"
    path(g, lim+f" A{r} {r} 0 0 0 {-w:.4f} {y}Z","url(#bursa)")
    path(g, lim, stroke="#CA9487", width=1.15)
    path(g,"M-80 -10 C-54 -2 -39 -22 -13 -15 S28 -4 50 -15 Q65 -21 80 -11",
         stroke="#E2AFA2",width=4.2)
    for xx,yy,ang in [(-71,-9,-5),(-61,-10,-8),(-50,-14,-13),(-38,-16,-5),(-26,-15,9),
                        (-13,-12,14),(1,-8,8),(15,-7,-5),(30,-9,-12),(45,-14,-12),
                        (59,-17,-1),(71,-14,15)]:
        ellipse(g,xx,yy,3,1.15,"#AD7D73",transform=f"rotate({ang} {xx} {yy})")
    capillaries = [
        ("M-75 -30 C-57 -33 -51 -43 -35 -41 S-9 -38 7 -51 S37 -59 51 -51",5.6),
        ("M-52 -38 C-55 -52 -44 -61 -37 -56 S-39 -43 -30 -42",3.8),
        ("M-21 -40 C-15 -51 -21 -61 -13 -66 S1 -66 6 -61",3.5),
        ("M-6 -43 C5 -40 4 -29 14 -31 S24 -46 29 -53",3.6),
        ("M19 -58 C17 -65 24 -69 29 -69",2.8),
        ("M34 -56 C47 -59 51 -46 64 -44",3.7),
        ("M-56 -36 C-48 -33 -50 -24 -40 -23",2.9),
        ("M8 -51 C4 -56 8 -61 15 -64",2.7),
    ]
    for d,width in capillaries:
        path(g,d,stroke="#C85A53",width=width,stroke_linecap="round")
    for d,width in capillaries:
        path(g,d,stroke="#F8CEC1",width=width*.42,stroke_linecap="round")
    for x,y in [(-43,-55),(-34,-41),(-12,-65),(9,-50),(33,-56),(47,-53),(10,-32)]:
        ellipse(g,x,y,1.25,.68,"#AC6359")
    for x,y,ang in [(-40,-30,-16),(33,-33,20),(-15,-55,55)]:
        m=group(g,transform=f"translate({x} {y}) rotate({ang})")
        path(m,"M-6 -1 L-8 -4 -4 -3 Q-2 -7 1 -4 L5 -6 4 -3 Q8 -3 6 1 L8 3 4 3 Q3 6 0 4 L-4 6 -3 3 Q-7 3 -6 -1Z",
             "#73A99C","#488173",.63)
        path(m,"M-2 -1 Q0 -3 2 -1 Q3 2 0 2 Q-3 2 -2 -1Z",TEAL)
    for x,y,ang in [(-27,-64,-29),(52,-37,19),(4,-20,-8),(-61,-23,-18)]:
        p=group(g,transform=f"translate({x} {y}) rotate({ang})")
        path(p,"M-8 0 Q-2 -3 2 -1 L8 0 Q2 1 -2 2Z","#94A2A6")
        ellipse(p,0,0,2.3,.85,"#475569")
    collagen_rupture(lens)
    circle(lens, 0, 0, LENS_RADIUS, "none", stroke="#608E87", stroke_width=1.35)
    label(parent, cx-2, 176, "Vascularized", 12.8, MUTED, text_anchor="middle")
    label(parent, cx-2, 193, "subacromial bursa", 13.0, font_weight="bold", text_anchor="middle")
    path(parent, f"M{cx} 202 V239", stroke="#84A19B", width=1)
    path(parent, f"M{cx-1} 364 V374", stroke="#84A19B", width=1)
    label(parent, cx, 392, "Torn supraspinatus", 13.4, font_weight="bold", text_anchor="middle")
    label(parent, cx, 410, "collagen", 13, MUTED, text_anchor="middle")


def collagen_rupture(lens):
    # Each stump has its own free edge. The gap stays open to the lens rim.
    r = LENS_RADIUS
    for mirror, edge in [(1, 11), (-1, 10)]:
        stump = group(lens, transform=f"scale({mirror} 1)", stroke_linecap="round")
        bottom = sqrt(r*r-edge*edge)
        y0 = 5 if mirror == 1 else 7
        outer = sqrt(r*r-y0*y0)
        margin = ("L-10 9 -16 13 -12 18 -17 23 -11 28 -15 34 -12 40 -15 45 -11 50"
                  if mirror == 1 else
                  "L-14 11 -10 16 -15 21 -12 26 -16 32 -10 37 -15 43 -12 48")
        path(stump, f"M{-outer:.3f} {y0} Q-45 10 -32 5 T-13 5 {margin} "
             f"L{-edge} {bottom:.3f} A{r} {r} 0 0 1 {-outer:.3f} {y0}Z", "url(#tendon)")
        colors = ("#789F9F", "#9CBFB6", "#709695", "#8AB0A7")
        levels = (9, 13, 19, 24, 28, 35, 39, 45, 52) if mirror == 1 else (11, 15, 21, 25, 31, 37, 42, 47, 53)
        loose_ends = ("q1.7 -3 4.1 -3.4", "q2 -.3 2.8 1.8 t2.5 1.1",
                      "q2.7 -1.3 2.5 -3.5 q-.2 -1 1.1 -1.3",
                      "q1.2 3.4 4 3.1", "q1.7 .8 2.6 -.6 t2.5 -.4")
        for i, y in enumerate(levels):
            left = -sqrt((r-1.4)**2-y*y)
            tip = -14 - ((i*3 + mirror) % 5)
            span = tip-left
            curl = (-2.4, 1.6, -1, 2.7)[(i+mirror) % 4]
            ridge = (f"M{left:.2f} {y:.1f} q{span*.23:.2f} -2.8 {span*.51:.2f} -1.1 "
                     f"T{tip-4} {y:.1f} q2.5 -.2 4 {curl:.1f}")
            path(stump, ridge, stroke=colors[i%4], width=1.1)
            path(stump, ridge, stroke="#F1F5EC", width=.7, transform="translate(0 1.4)")
            if i < 8:
                path(stump, f"M{tip-3} {y+.5:.1f} q2.7 .7 4 -.2 "
                     + loose_ends[(i+mirror) % 5], stroke="#719791", width=.78)
        for xx, yy, ang in [(-40,15,-6), (-27,29,8), (-34,39,-8), (-19,49,-4)]:
            ellipse(stump, xx, yy, 3.4, .8, "#52777C", transform=f"rotate({ang} {xx} {yy})")


MOLECULES = [("ILA","O=C(O)C(O)Cc1c[nH]c2ccccc12","C11H11NO3"),
             ("IAld","O=Cc1c[nH]c2ccccc12","C9H7NO"),("Butyrate","CCCC(=O)[O-]","C4H7O2-")]


def molecules(parent, names, centers):
    """Measure transparency at 4× raster resolution; place original vector paths only."""
    for (key,smiles,formula),center in zip(MOLECULES,centers):
        mol=Chem.MolFromSmiles(smiles)
        assert rdMolDescriptors.CalcMolFormula(mol)==formula
        rdDepictor.Compute2DCoords(mol)
        drawer=rdMolDraw2D.MolDraw2DSVG(300,180)
        opt=drawer.drawOptions()
        rdMolDraw2D.SetACS1996Mode(opt,1.5)
        opt.clearBackground=False
        opt.fixedBondLength=18
        opt.fixedFontSize=14
        opt.bondLineWidth=1.5
        opt.scaleBondWidth=False
        opt.useBWAtomPalette()
        drawer.DrawMolecule(mol)
        bond=next(b for b in mol.GetBonds() if b.GetBeginAtom().GetSymbol()==b.GetEndAtom().GetSymbol()=="C")
        p,q=[drawer.GetDrawCoords(i) for i in (bond.GetBeginAtomIdx(),bond.GetEndAtomIdx())]
        scale=15/hypot(p.x-q.x,p.y-q.y)
        drawer.FinishDrawing()
        raw=ET.fromstring(drawer.GetDrawingText())
        measure=ET.Element("svg",xmlns="http://www.w3.org/2000/svg",width="300",height="180")
        for ink in raw.findall(".//{*}path"):
            attrs=dict(field.split(":",1) for field in ink.get("style","").split(";") if ":" in field)
            element(measure,"path",d=ink.get("d"),**{"fill":ink.get("fill","#233A43"),**attrs})
        pix=resvg_py.svg_to_bytes(svg_string=ET.tostring(measure,encoding="unicode"),width=1200,height=720)
        left,top,right,bottom=[n/4 for n in Image.open(BytesIO(pix)).convert("RGBA").getchannel("A").getbbox()]
        assert (right-left)*scale < 106
        g=group(parent,id=f"structure-{key}",transform=f"translate({center:.3f} 294) scale({scale:.7f}) translate({-(left+right)/2:.3f} {-bottom:.3f})")
        g.extend(list(measure))
        # Arial capitals rise 8.6 units at a 12 px font size.
        label(parent,center,307.5,names.get(key,key),12,font_weight="bold",text_anchor="middle")
