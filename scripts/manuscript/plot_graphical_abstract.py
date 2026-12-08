"""Build the editable SVG, then render that file with Chromium, resvg and MuPDF."""
import base64
from io import BytesIO
from itertools import combinations
import os
from pathlib import Path
import re
import sys
import subprocess
import time
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
for key, name in {
    "TMP": ".tmp", "TEMP": ".tmp", "TMPDIR": ".tmp", "PIP_CACHE_DIR": ".cache/pip",
    "MPLCONFIGDIR": ".cache/mpl",
}.items():
    folder = ROOT / name
    folder.mkdir(parents=True, exist_ok=True)
    os.environ[key] = str(folder)

sys.path.insert(0, str(Path(__file__).resolve().parent))
if (ROOT / ".tools/roadmap").is_dir():
    os.environ.setdefault("PLAYWRIGHT_BROWSERS_PATH", str(ROOT / ".tools/roadmap"))
    sys.path.insert(0, str(ROOT / ".tools/roadmap"))
import shutil
import pandas as pd
import pymupdf as fitz
import resvg_py
from fontTools import subset
from fontTools.ttLib import TTFont
from PIL import Image, ImageFont
from playwright.sync_api import sync_playwright

from figure_vector_art import MUTED, NICHE_DX, TEAL, circle, element, ellipse, group, label, lumen, molecules, niche, organ, paints, path, vessel

OUT = ROOT / "results/figures"
QA = ROOT / ".tmp/graphical_abstract_qa"
FONT = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"


def _resolve_chrome() -> Path:
    if env_chrome := os.environ.get("CHROME_EXECUTABLE"):
        return Path(env_chrome)
    for candidate in (
        Path("C:/Program Files/Google/Chrome/Application/chrome.exe"),
        Path("C:/Program Files (x86)/Google/Chrome/Application/chrome.exe"),
        Path("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"),
    ):
        if candidate.is_file():
            return candidate
    for binary in ("google-chrome", "chromium", "chromium-browser", "chrome"):
        if found := shutil.which(binary):
            return Path(found)
    return Path("C:/Program Files/Google/Chrome/Application/chrome.exe")


CHROME = _resolve_chrome()
BOLD = {"font_weight": "bold"}
ITALIC_BOLD = {"font_style": "italic", **BOLD}
TRACK_LEFT, TRACK_RIGHT = 830, 1184
TRACK_A, TRACK_B = (180, 148), (398, 104)


def table(stem):
    return pd.read_csv(ROOT / "results/tables" / (stem+".tsv"), sep="\t")


def data_labels():
    plasma = table("M0_plasma_metabolites_reported").set_index("metabolite")
    evidence = table("M5_signed_signature_evidence")
    names, directions = {}, []
    for key, analyte, compound in [
        ("ILA", "indolelactic acid", "Indole-3-lactic acid"),
        ("IAld", "indole-3-carboxaldehyde", "Indole-3-carboxaldehyde"),
    ]:
        descriptions = " ".join(evidence.loc[evidence.compound.eq(compound), "description"].dropna())
        names[key] = re.search(r"\b" + key + r"\b", descriptions)[0]
        fc = plasma.at[analyte, "reported_FC_dRCT_vs_control"]
        directions.append(names[key]+(" ↓" if fc < 1 else " ↑" if fc > 1 else " ↔"))
    hits = table("M2_oral_confounding_sensitivity").query("row_type == 'taxon'").set_index("taxon")
    hits = hits.loc[["Blautia", "Anaerostipes caccae", "Clostridium leptum"]]
    assert (hits.adjusted_pvalue < .05).all()
    signs = set(hits.adjusted_beta.map(lambda x: "↓" if x < 0 else "↑" if x > 0 else "↔"))
    assert len(signs) == 1, "A shared direction arrow requires concordant taxon effects."
    taxa = [re.sub(r"^([A-Z])[a-z]+ ", r"\1. ", n) for n in hits.index]
    fits = table("M5_baseline_faecalibacterium_interaction")
    row, = fits.query("row_type == 'within_intervention' and intervention == 'Anaerostipes_caccae' "
                      "and metric == 'maximum_export' and predictor == 'baseline_faecalibacterium_relab'").itertuples()
    threshold = f"{-100*row.intercept/row.slope:.1f}%"
    comparison = "<" if row.slope < 0 else ">"
    predictor = row.predictor.split("_")[1].capitalize()
    candidate = re.sub(r"^([A-Z])[a-z]+_", r"\1. ", row.intervention)
    return names, directions, taxa, signs.pop(), predictor, comparison, threshold, candidate


def headings(svg):
    guides = group(svg, id="stages")
    title_font = ImageFont.truetype(str(FONT / "arialbd.ttf"), 1550)
    stages = [
        (18, 356, "Colonic Dysbiosis & Metabolite Deficit", "#98564D", "#F9EBE8", True),
        (402, 784, "Subacromial Bursal Niche Remodeling", TEAL, "#E6F4F1", True),
        (TRACK_LEFT, TRACK_RIGHT, "Microbiome-Stratified Translation", "#435D72", "#EAEEF3", True),
    ]
    for number, (left, right, title, accent, tint, centered) in enumerate(stages, start=1):
        group_width = 30 + title_font.getlength(title) / 100
        start_x = round((left + right - group_width) / 2, 2) if centered else left
        element(guides, "rect", x=start_x, y=17, width=22, height=22, rx=6, fill=tint)
        label(guides, round(start_x + 11, 2), 32.8, str(number), 13.5, accent, text_anchor="middle", **BOLD)
        label(guides, round(start_x + 30, 2), 33.4, title, 15.5, **BOLD)
        path(guides, f"M{left} 48 H{right}", stroke=accent, width=1.75,
             opacity=0.35, stroke_linecap="round")
    for cx in (379, 807):
        path(guides, f"M{cx-2.5} 23.5 L{cx+2.5} 28 L{cx-2.5} 32.5",
             stroke="#94A3B8", width=1.6, stroke_linecap="round", stroke_linejoin="round")

    note = "No MR or coloc support "
    methods = "(tested traits & loci)"
    # Measure the native Arial advances at 100x for subpixel precision.
    font = ImageFont.truetype(str(FONT / "arial.ttf"), 1200)
    text_width = font.getlength(note + methods) / 100
    pill_w = round(42-18 + text_width + 12.5, 2)
    pill_x = round((18 + 356 - pill_w) / 2, 2)
    element(guides, "rect", id="mr-pill", x=pill_x, y=63, width=pill_w,
            height=25, rx=12.5, fill="#F8FAFC", stroke="#E2E8F0", stroke_width=1)
    cx_icon = round(pill_x + 13, 2)
    path(guides, f"M{cx_icon-3} 72.5 L{cx_icon+3} 78.5 M{cx_icon+3} 72.5 L{cx_icon-3} 78.5",
         stroke="#64748B", width=1.5, stroke_linecap="round")
    label(guides, round(pill_x + 24, 2), 79.8, [(note, {"fill": "#475569"}), (methods, {"fill": "#64748B"})],
          12, id="mr-pill-text")


def pathway_table(svg):
    g=group(svg,id="cellular-localization")
    label(g,626,198.5,"Candidate target cells",13.8,MUTED,font_weight="bold")
    label(g,626,214.5,"(tendon & muscle atlases)",11.2,"#64748B")
    element(g,"rect",id="localization-card",x=624,y=224,width=160,height=242,rx=8,
            fill="#F8FAFC",stroke="#E2E8F0",stroke_width=1)
    for divider_y in (315,397):
        path(g,f"M637 {divider_y} H771",stroke="#E2E8F0",width=1)
    for y,color,first,marker,target in [
        (247,TEAL,"Macrophages / TSPC /","CD74","AHR–NFE2L2"),
        (348,"#3B6E8C","","CD55","HDAC1–3 / TGF-β"),
        (429,"#8C6252","","MYL9","GPX4"),
    ]:
        circle(g,640,y-4.5,3.8,color)
        if first:
            label(g,648,y,first,12.2)
        baseline=y+19 if first else y
        # Arial contains '+', but does not ship U+207A. Raise the native plus
        # with tspan coordinates; it retains the same editable family and face.
        label(g,648,baseline,[(marker,{}),("+",{"font_size":"9.5","y":baseline-5}),
                               (" FAPs",{"y":baseline})],13.6)
        # One native vector arrow per row, with identical ink and weight.
        arrow_y = baseline + 19.5
        path(g, f"M637 {arrow_y} h11 m-3.3 -3 3.3 3 -3.3 3", stroke="#334155",
             width=1.55, stroke_linecap="round", stroke_linejoin="round")
        label(g,654,baseline+24,target,13.8,**BOLD)


def translation(svg, names, predictor, comparison, threshold, candidate):
    g=group(svg,id="translation")
    branch=group(g,id="localization-fork")
    path(branch,"M817 254 H811 Q803 254 803 262 V442 Q803 450 811 450 H817 M784 345 H803",
         stroke="#64748B",width=1.5,stroke_linecap="round",stroke_linejoin="round")
    for y in (254,450):
        path(branch,f"M822 {y} l-5.5 -3 v6 Z",fill="#64748B")
    def module(y,h,accent):
        element(g,"rect",x=TRACK_LEFT,y=y,width=TRACK_RIGHT-TRACK_LEFT,height=h,fill="#F8FAFC")
        element(g,"rect",x=TRACK_LEFT,y=y,width=3.5,height=h,fill=accent)
    inset = TRACK_LEFT + 14
    module(*TRACK_A,TEAL)
    label(g,inset,207,[("Track A",{"fill":TEAL,**BOLD}),("\u00a0\u00a0|\u00a0\u00a0Local Small-Molecule Hypothesis",BOLD)],14.8)
    centers = [TRACK_LEFT + fraction*(TRACK_RIGHT-TRACK_LEFT) for fraction in (.18,.50,.81)]
    molecules(g,names,centers)
    module(*TRACK_B,"#475569")
    label(g,inset,424,[("Track B",{"fill":"#475569",**BOLD}),("\u00a0\u00a0|\u00a0\u00a0Host-Stratified Live Biotherapeutics",BOLD)],15.0)
    label(g,inset,454,[("Fitted mean crosses 0:\u00a0",{}),("Baseline\u00a0",BOLD),(predictor,ITALIC_BOLD),
                      (f"\u00a0=\u00a0{threshold}",BOLD)],10.3)
    label(g,inset,479,[("Candidate intervention:\u00a0",{}),("Butyrate-producing LBP (",BOLD),
                      (candidate,ITALIC_BOLD),(")",BOLD)],11.6)


def embed_fonts(defs, svg):
    chars = "".join("".join(t.itertext()) for t in svg.iter("text"))
    rules = []
    fonts = [("arial","normal","normal"), ("arialbd","bold","normal"),
             ("ariali","normal","italic"), ("arialbi","bold","italic")]
    for file,weight,style in fonts:
        with TTFont(FONT / (file+".ttf"), recalcTimestamp=False) as font:
            assert set(map(ord,chars)) <= font.getBestCmap().keys(), file
            options = subset.Options()
            options.drop_tables.append("meta")
            sub = subset.Subsetter(options=options)
            sub.populate(text=chars)
            sub.subset(font)
            font.flavor="woff2"
            buf=BytesIO()
            font.save(buf)
        data=base64.b64encode(buf.getvalue()).decode("ascii")
        rules.append(f'@font-face{{font-family:Arial;font-style:{style};font-weight:{weight};'
                     f'src:url("data:font/woff2;base64,{data}") format("woff2")}}')
    element(defs,"style",type="text/css").text="\n".join(rules)


def build_svg(svg_path):
    names, directions, taxa, sign, predictor, comparison, threshold, candidate=data_labels()
    svg=ET.Element("svg",xmlns="http://www.w3.org/2000/svg",version="1.1",width="1200",height="675",viewBox="0 0 1200 675")
    element(svg,"title").text="Gut microbial deficits and the bursa–tendon interface in degenerative rotator cuff tears"
    element(svg,"desc").text=(
        "Clinical microbial and plasma associations, cell-type localization, and two candidate interventions. "
        "Digestive anatomy adapted from NIH BioArt, Human Digestive Tract 0001 (color and grayscale). "
        "Tissue microanatomy is schematic. Species assignments are approximate. "
        "The threshold is the fitted zero crossing for change in maximum export under simulated supplementation. "
        "Butyrate is depicted as its carboxylate anion. Molecular structures drawn with RDKit.")
    defs=element(svg,"defs")
    paints(defs)
    element(svg,"rect",width=1200,height=675,fill="#FFFFFF")
    headings(svg)
    ellipse(svg,143,340,140,204,"url(#colon-focus)")
    ellipse(svg,521+NICHE_DX,310,135,145,"url(#niche-focus)")
    vessel(svg)
    organ(svg,defs)
    lumen(svg,taxa,sign)
    label(svg,181,585,[("Systemic plasma:\u00a0\u00a0",{}),(directions[0],BOLD),("\u00a0\u00a0|\u00a0\u00a0",{"fill":"#91A2AA"}),
                      (directions[1],BOLD)],16.5)
    label(svg,298,607,"Symptomatic degenerative rotator cuff cohort vs. controls",12.2,MUTED,text_anchor="middle")
    zone2 = group(svg,transform=f"translate({NICHE_DX} 0)")
    niche(zone2)
    pathway_table(svg)
    translation(svg,names,predictor,comparison,threshold,candidate)
    embed_fonts(defs,svg)
    raw=ET.tostring(svg,encoding="unicode")
    svg_path.write_text('<?xml version="1.0" encoding="UTF-8"?>\n'+raw+"\n",encoding="utf-8")
    assert not any(s in raw for s in ("<foreignObject","<image",".cls-","<filter","<mask"))
    labels=["".join(t.itertext()) for t in svg.iter("text")]
    assert sum(bool(s.strip()) for s in labels)>=15
    return labels


def save_qa_views(im, stem):
    """Full views at 2 px per SVG unit, detail views at 4 px per unit."""
    im.resize((2400,1350),Image.Resampling.LANCZOS).save(QA/f"{stem}.png")
    for name, (x0,y0,x1,y1) in {
        "header_left": (0,0,430,155),
        "header_right": (350,0,1200,110),
        "focus": (580,160,1190,520),
        "corridor": (604,170,879,510),
        "shoulder": (338,132,615,260),
    }.items():
        box = (x0*im.width/1200, y0*im.height/675, x1*im.width/1200, y1*im.height/675)
        im.resize((4*(x1-x0),4*(y1-y0)), Image.Resampling.LANCZOS, box=box).save(
            QA/f"{stem}_{name}_2x.png")


def chromium_export(svg_path, pdf_path):
    with TemporaryDirectory(dir=QA,prefix="print-") as tmp:
        work=Path(tmp)
        env={**os.environ,"LOCALAPPDATA":str(work/"local"),"APPDATA":str(work/"roaming")}

        wrapper=work/"graphical_abstract.html"
        wrapper.write_text('<!doctype html><meta charset="utf-8"><title>Graphical Abstract</title><style>'
            '@page{size:240mm 135mm;margin:0}html,body{margin:0;width:240mm;height:135mm;overflow:hidden}'
            'iframe{display:block;border:0;width:1200px;height:675px;transform-origin:0 0;'
            f'transform:scale({240*96/25.4/1200})'+'}</style>'
            f'<iframe src="{svg_path.as_uri()}"></iframe>',encoding="utf-8")
        profile=work/"profile"
        proc=subprocess.Popen([str(CHROME),"--headless=new","--no-sandbox","--disable-gpu",
            "--disable-background-networking","--disable-component-update","--disable-breakpad",
            "--disable-crash-reporter","--no-first-run","--no-default-browser-check",
            "--allow-file-access-from-files","--remote-debugging-port=0",
            "--user-data-dir="+str(profile),"about:blank"],env=env,stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,creationflags=subprocess.CREATE_NO_WINDOW)
        try:
            port_file=profile/"DevToolsActivePort"
            for _ in range(100):
                if port_file.is_file():
                    break
                time.sleep(.1)
            endpoint="http://127.0.0.1:"+port_file.read_text().splitlines()[0]
            with sync_playwright() as pw:
                browser=pw.chromium.connect_over_cdp(endpoint,timeout=15000)
                ctx=browser.new_context(viewport={"width":1200,"height":675},device_scale_factor=5669/1200)
                pg=ctx.new_page()
                pg.goto(svg_path.as_uri(),wait_until="load")
                pg.evaluate("document.fonts.ready")
                def right_edge(words):
                    return pg.get_by_text(words,exact=True).evaluate(
                        "(node) => node.getBoundingClientRect().right")
                title_right = right_edge("Colonic Dysbiosis & Metabolite Deficit")
                assert title_right <= 350, title_right
                pill_right, pill_bottom = pg.locator("#mr-pill").evaluate(
                    "(node) => { const r = node.getBoundingClientRect(); return [r.right, r.bottom]; }")
                pill_padding = pill_right - pg.locator("#mr-pill-text").evaluate(
                    "(node) => node.getBoundingClientRect().right")
                assert 11.5 <= pill_padding <= 14.5, pill_padding
                assert pill_right <= 356 and pill_bottom <= 88.5, (pill_right, pill_bottom)
                print(f"Column 1 title right {title_right:.2f}, MR pill right {pill_right:.2f}, "
                      f"bottom {pill_bottom:.2f}, text right padding {pill_padding:.2f} SVG px.")
                left, right = pg.locator("#localization-card").evaluate(
                    "(node) => { const r = node.getBoundingClientRect(); return [r.left, r.right]; }")
                assert left >= 623, left
                cell_padding = right - right_edge("Macrophages / TSPC /")
                target_padding = right - right_edge("HDAC1–3 / TGF-β")
                assert min(cell_padding, target_padding) >= 11.5, (cell_padding, target_padding)
                line = pg.locator("#translation text").filter(has_text="Fitted mean crosses 0")
                padding = TRACK_RIGHT-line.evaluate("(node) => node.getBoundingClientRect().right")
                assert padding >= 10
                print(f"Lens-to-card gap {left-611:.1f}, Macrophages/TSPC right padding {cell_padding:.1f}, "
                      f"HDAC1–3 / TGF-β right padding {target_padding:.1f}, "
                      f"Track B text right padding {padding:.1f} SVG px.")
                with Image.open(BytesIO(pg.screenshot(animations="disabled"))) as im:
                    assert im.size == (5669,3189), im.size
                    im.save(svg_path.with_suffix(".png"),dpi=(600.05,600.05))
                    save_qa_views(im, "from_svg_chrome")
                pg.goto(wrapper.as_uri(),wait_until="load")
                pg.frames[-1].evaluate("document.fonts.ready")
                content=pg.pdf(prefer_css_page_size=True,print_background=True)
                ctx.close()
                browser.new_browser_cdp_session().send("Browser.close")
        finally:
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.terminate()
                proc.wait()
        # Chromium quantizes physical paper dimensions. Set the exact MediaBox
        # without re-rendering the page content or its font/shading resources.
        with fitz.open(stream=content,filetype="pdf") as d:
            d[0].set_mediabox(fitz.Rect(0,0,240*72/25.4,135*72/25.4))
            d.set_metadata({"title": "Graphical Abstract"})
            d.save(pdf_path,garbage=4,deflate=True)


def export_and_check():
    QA.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(parents=True,exist_ok=True)
    svg_path=OUT/"Graphical_Abstract.svg"
    pdf_path=svg_path.with_suffix(".pdf")
    labels=build_svg(svg_path)
    chromium_export(svg_path,pdf_path)
    # resvg has no CSS webfont loader. Feed its isolated font database the four
    # font faces from this exact SVG, without a dependency on host fonts.
    with TemporaryDirectory(dir=QA,prefix="fonts-") as font_tmp:
        files=[]
        for i,data in enumerate(re.findall(r"data:font/woff2;base64,([^\x22]+)",svg_path.read_text("utf-8"))):
            with TTFont(BytesIO(base64.b64decode(data))) as font:
                font.flavor=None
                file=Path(font_tmp)/f"face{i}.ttf"
                font.save(file)
                files.append(str(file))
        assert len(files)==4
        png=resvg_py.svg_to_bytes(svg_path=str(svg_path),width=5669,height=3189,dpi=600.,
                                  skip_system_fonts=True,font_files=files)
    with Image.open(BytesIO(png)) as im:
        assert im.size==(5669,3189), im.size
        save_qa_views(im, "from_svg_resvg")
    with fitz.open(svg_path) as d:
        save_qa_views(d[0].get_pixmap(matrix=fitz.Matrix(4,4)).pil_image(), "from_svg_mupdf")
    fitz.TOOLS.set_small_glyph_heights(True)
    with fitz.open(pdf_path) as d:
        assert len(d)==1
        pg=d[0]
        # MuPDF's image-info device synthesizes bitmaps for vector shadings.
        # Inspect real PDF image resources and inline-image paint operators.
        assert not pg.get_images(full=True)
        streams=[*pg.get_contents(),*[item[0] for item in pg.get_xobjects()]]
        assert not any(re.search(rb"(?:^|\s)BI\s", d.xref_stream(x)) for x in streams)
        assert max(abs(x*25.4/72-y) for x,y in zip((pg.rect.width,pg.rect.height),(240,135))) < .001
        fonts=pg.get_fonts(full=True)
        assert fonts and all("Arial" in f[3] and f[1]=="ttf" and d.extract_font(f[0])[3] for f in fonts), fonts
        normalize=lambda s: re.sub(r"\s+", "",s)
        extracted=normalize(pg.get_text())
        for expected in labels:
            assert normalize(expected) in extracted,(expected,pg.get_text())
        lines=[line for block in pg.get_text("dict")["blocks"] for line in block.get("lines",[])]
        for a,b in combinations(lines,2):
            ov=fitz.Rect(a["bbox"]) & fitz.Rect(b["bbox"])
            assert ov.width<.12 or ov.height<.12,(a,b)
        save_qa_views(pg.get_pixmap(matrix=fitz.Matrix(4800/pg.rect.width,2700/pg.rect.height)).pil_image(),
                      "from_pdf_mupdf")
    print(f"{len(labels)} SVG labels, {len(fonts)} embedded Arial faces, no PDF image objects or overlapping text lines.")
    print("PDF 240 × 135 mm; PNG 5669 × 3189, 600 dpi; four QA renders in",QA)


if __name__=="__main__":
    export_and_check()
