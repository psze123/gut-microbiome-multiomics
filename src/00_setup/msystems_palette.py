"""Low-saturation color palettes and Matplotlib style helpers for multi-panel figures."""
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

# Core low-saturation Morandi scientific tones (S ~ 0.35-0.52, V ~ 0.55-0.78)
SLATE_BLUE = "#4B799C"
DUSTY_CORAL = "#C06C5D"
SAGE_TEAL = "#4D8B82"
OCHRE_GOLD = "#C89D54"
DUSTY_PLUM = "#94748F"
SKY_SLATE = "#78A2BE"
STONE_GRAY = "#7D858C"
NEUTRAL_SLATE = "#9DA5AC"
LIGHT_STONE = "#E8ECEF"
SOFT_BOX_BG = "#F2F5F7"
CHARCOAL = "#2B2D2F"

# Two-tier statistical significance colors (matching Fig1-Fig3 conventions)
TIER_COLORS = {
    "Tier 1": SAGE_TEAL,
    "Tier 2": DUSTY_CORAL,
    "not_selected": NEUTRAL_SLATE,
}

# Colocalization H0-H4 stacked bar palette
COLOC_PALETTE = [
    "#E3E7EA",  # H0
    "#85A5BD",  # H1
    "#D6B982",  # H2
    "#AE89A5",  # H3
    "#4D8B82",  # H4
]

# M5 7-arm strain/intervention palette (softened Okabe-Ito into Morandi space)
MORANDI_STRAINS = [
    "#4B799C",  # B. wexlerae (slate blue)
    "#C89D54",  # A. caccae (muted ochre)
    "#4D8B82",  # E. tayi (sage teal)
    "#B47B96",  # C. leptum (dusty mauve)
    "#78A2BE",  # C. scindens (sky slate)
    "#C06C5D",  # Combination (dusty terracotta)
    "#7D858C",  # F. prausnitzii [benchmark] (stone gray)
]

# M5 dose-ablation 5-line palette
MORANDI_LINES = [
    "#4B799C",
    "#C06C5D",
    "#4D8B82",
    "#94748F",
    "#C89D54",
]

# Unified Morandi diverging colormap (slate-blue -> alabaster -> dusty terracotta)
MORANDI_DIV = LinearSegmentedColormap.from_list(
    "morandi_div",
    ["#3E6B89", "#7EA3BE", "#CBD9E3", "#F6F5F2", "#E8CAC2", "#CF8D7D", "#B55446"],
    N=256,
)
MORANDI_DIV.set_bad("#ECEFF1")

# Unified Morandi sequential colormaps
MORANDI_SEQ_TEAL = LinearSegmentedColormap.from_list(
    "morandi_seq_teal",
    ["#F4F3EE", "#C9DDD7", "#80B1A8", "#437E77", "#254E4A"],
    N=256,
)
MORANDI_SEQ_TEAL.set_bad("#EAEFF2")

MORANDI_SEQ_OLIVE = LinearSegmentedColormap.from_list(
    "morandi_seq_olive",
    ["#F4F3EE", "#D5DDD0", "#9AB094", "#5F7E5B", "#334C32"],
    N=256,
)
MORANDI_SEQ_OLIVE.set_bad("#EAEFF2")

MORANDI_BRBG = LinearSegmentedColormap.from_list(
    "morandi_brbg",
    ["#7F5534", "#B38A62", "#DECAB2", "#F6F4EF", "#C5DDD8", "#6EA39B", "#2D6862"],
    N=256,
)
MORANDI_BRBG.set_bad("#EAEFF2")


def apply_msystems_style(base_size=9.5):
    """Apply standardized publication Matplotlib rcParams."""
    import matplotlib.pyplot as plt
    plt.rcdefaults()
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Segoe UI", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.bfit": "Arial:italic:bold",
        "font.size": base_size,
        "axes.titlesize": base_size + 1.5,
        "axes.titleweight": "bold",
        "axes.titlepad": 8.0,
        "axes.labelsize": base_size + 0.3,
        "axes.labelcolor": CHARCOAL,
        "xtick.labelsize": base_size - 0.5,
        "ytick.labelsize": base_size - 0.5,
        "xtick.color": "#454E54",
        "ytick.color": "#353C42",
        "text.color": CHARCOAL,
        "axes.edgecolor": "#6E7780",
        "axes.linewidth": 0.75,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 3.2,
        "ytick.major.size": 3.2,
        "legend.frameon": False,
        "legend.fontsize": base_size - 0.6,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def panel_title(ax, letter, title, pad=8.0, letter_size=None, title_size=None):
    """Set consistent left-aligned panel badge + title across all figures."""
    import matplotlib.pyplot as plt
    bs = plt.rcParams.get("font.size", 9.5)
    ts = title_size or (bs + 1.4)
    # Render bold letter followed by clean medium-bold title
    ax.set_title(
        f"$\\mathbf{{{letter}}}$  {title}",
        loc="left",
        pad=pad,
        fontsize=ts,
        fontweight="semibold",
        color=CHARCOAL,
    )


def minimal_umap_axes(ax, xlabel="UMAP 1", ylabel="UMAP 2", frac=0.19):
    """Replace full bounding box on UMAP axes with clean Scanpy/Nature corner arrows."""
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    x0, y0 = 0.02, 0.03
    arrow_kw = dict(
        xycoords="axes fraction", textcoords="axes fraction",
        arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.38", lw=0.95, color="#454E54"),
    )
    ax.annotate("", xy=(x0 + frac, y0), xytext=(x0, y0), **arrow_kw)
    ax.annotate("", xy=(x0, y0 + frac * 1.15), xytext=(x0, y0), **arrow_kw)
    import matplotlib.pyplot as plt
    lbl_fs = max(7.8, plt.rcParams.get("font.size", 9.5) - 1.2)
    ax.text(x0 + frac * 0.5, y0 - 0.045, xlabel, transform=ax.transAxes,
            ha="center", va="top", fontsize=lbl_fs, color="#454E54", fontweight="medium")
    ax.text(x0 - 0.028, y0 + frac * 0.58, ylabel, transform=ax.transAxes,
            ha="right", va="center", rotation=90, fontsize=lbl_fs, color="#454E54", fontweight="medium")


# Morandi 20-color categorical palette (softened tab20 preserving hue order)
MORANDI_TAB20_HEX = [
    "#4B799C", "#9BB7CC",
    "#C98A5B", "#DFB693",
    "#578E68", "#9EC2A7",
    "#B85E5A", "#D99C97",
    "#8A749E", "#B9AAC8",
    "#8C6B5E", "#BBA298",
    "#B87E9C", "#D6AFC3",
    "#7C8389", "#B4B9BE",
    "#A6A454", "#CCC98E",
    "#4F939E", "#98C3CA",
]


def _rgb_to_hsv_vec(rgb):
    """Convert (N, 3) float32 RGB [0, 1] to HSV [0, 1]."""
    mx = rgb.max(axis=1)
    mn = rgb.min(axis=1)
    df = mx - mn
    s = np.where(mx > 1e-6, df / np.maximum(mx, 1e-6), 0.0)
    v = mx
    h = np.zeros_like(mx)
    mask = df > 1e-6
    r, g, b = rgb[:, 0], rgb[:, 1], rgb[:, 2]
    rm = mask & (mx == r)
    gm = mask & (mx == g)
    bm = mask & (mx == b)
    h[rm] = ((g[rm] - b[rm]) / df[rm]) % 6.0
    h[gm] = ((b[gm] - r[gm]) / df[gm]) + 2.0
    h[bm] = ((r[bm] - g[bm]) / df[bm]) + 4.0
    h = (h / 6.0) % 1.0
    return h, s, v


def _hsv_to_rgb_vec(h, s, v):
    """Convert HSV [0, 1] vectors back to (N, 3) float32 RGB [0, 1]."""
    h6 = h * 6.0
    i = np.floor(h6).astype(np.int32) % 6
    f = h6 - np.floor(h6)
    p = v * (1.0 - s)
    q = v * (1.0 - f * s)
    t = v * (1.0 - (1.0 - f) * s)
    rgb = np.zeros((len(h), 3), dtype=np.float32)
    for k, vals in enumerate([(v, t, p), (q, v, p), (p, v, t), (p, q, v), (t, p, v), (v, p, q)]):
        m = i == k
        if np.any(m):
            rgb[m, 0] = vals[0][m]
            rgb[m, 1] = vals[1][m]
            rgb[m, 2] = vals[2][m]
    return np.clip(rgb, 0.0, 1.0)


def harmonize_umap_tab20_image(rgb_u8):
    """Remap bright matplotlib tab20 pixels on white background into MORANDI_TAB20_HEX while keeping anti-aliasing."""
    import matplotlib.pyplot as plt
    arr = rgb_u8.astype(np.float32) / 255.0
    orig_shape = arr.shape
    flat = arr.reshape(-1, 3)

    tab20 = np.array([c[:3] for c in plt.get_cmap("tab20").colors], dtype=np.float32)
    morandi = np.array(
        [[int(hx[i:i+2], 16) / 255.0 for i in (1, 3, 5)] for hx in MORANDI_TAB20_HEX],
        dtype=np.float32,
    )

    # Identify non-white pixels (anti-aliased scatter dots on white bg)
    bg_dist = 1.0 - flat.min(axis=1)
    active = bg_dist > 0.03
    if not np.any(active):
        return rgb_u8

    px = flat[active]
    # Estimate alpha t assuming px = (1 - t)*1 + t*C -> C_est = 1 - (1 - px)/t
    # For each tab20 color C, optimal t projecting (1 - px) onto (1 - C):
    v_px = 1.0 - px  # (M, 3)
    v_ref = 1.0 - tab20  # (20, 3)
    ref_norm2 = np.sum(v_ref ** 2, axis=1)  # (20,)
    dots = v_px @ v_ref.T  # (M, 20)
    t_mat = np.clip(dots / np.maximum(ref_norm2[None, :], 1e-6), 0.05, 1.15)
    # Reconstruction error in RGB space
    recon = t_mat[:, :, None] * v_ref[None, :, :]
    err = np.sum((v_px[:, None, :] - recon) ** 2, axis=2)
    best_idx = np.argmin(err, axis=1)
    best_t = np.clip(t_mat[np.arange(len(px)), best_idx], 0.0, 1.0)

    new_px = (1.0 - best_t[:, None]) * 1.0 + best_t[:, None] * morandi[best_idx]
    out = flat.copy()
    out[active] = np.clip(new_px, 0.0, 1.0)
    return (out.reshape(orig_shape) * 255.0 + 0.5).astype(np.uint8)


def soften_heatmap_image(rgb_u8, sat_scale=0.72, val_floor=0.18):
    """Apply subtle Morandi desaturation to archived heatmap/colorbar rasters while preserving neutrals."""
    arr = rgb_u8.astype(np.float32) / 255.0
    orig_shape = arr.shape
    flat = arr.reshape(-1, 3)
    h, s, v = _rgb_to_hsv_vec(flat)
    mask = s > 0.12
    s_new = np.where(mask, np.clip(s * sat_scale, 0.0, 1.0), s)
    v_new = np.where(mask & (v < 0.85), np.clip(val_floor + (1.0 - val_floor) * v, 0.0, 0.94), v)
    out = _hsv_to_rgb_vec(h, s_new, v_new)
    return (out.reshape(orig_shape) * 255.0 + 0.5).astype(np.uint8)
