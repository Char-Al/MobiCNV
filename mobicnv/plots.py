"""Per-sample CNV profile plots, in the spirit of CNVkit scatter profiles and
ExomeDepth depth plots: genomic position on x, normalised ratio on y,
chromosomes alternately shaded, points coloured by MobiCNV advice and a
running-median line as a lightweight segmentation guide."""
import bisect
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ADVICE_COLORS = {
    "HomDel": "#E74C3C",
    "HetDel": "#E67E22",
    "HetDup": "#3498DB",
    "HomDup": "#8E44AD",
    "Normal": "#9E9E9E",
}

CHROM_ORDER = {str(n): n for n in range(1, 23)}
CHROM_ORDER.update({"X": 23, "Y": 24, "M": 25, "MT": 25})


def chrom_sort_key(chrom):
    name = chrom[3:] if chrom.startswith("chr") else chrom
    return (CHROM_ORDER.get(name, 90), name)


def collect_sample_regions(prm, sample):
    """prm -> [(chrom, start, ratio, advice)] for one sample, sorted along the genome."""
    regions = []
    for coordinate in prm:
        metrics = prm[coordinate].get(sample)
        if metrics is None:
            continue
        regions.append((coordinate[1], int(coordinate[2]),
                        metrics["normalisedRatio"], metrics["MobiAdvice"]))
    regions.sort(key=lambda r: (chrom_sort_key(r[0]), r[1]))
    return regions


def running_median(values, window=11):
    half = window // 2
    medians = []
    for i in range(len(values)):
        lo = max(0, i - half)
        hi = min(len(values), i + half + 1)
        chunk = sorted(values[lo:hi])
        medians.append(chunk[len(chunk) // 2])
    return medians


def plot_sample(sample, regions, out_png, thresholds):
    fig, ax = plt.subplots(figsize=(14, 4.5), dpi=120)

    chroms = sorted({r[0] for r in regions}, key=chrom_sort_key)
    offsets = {}
    offset = 0
    for chrom in chroms:
        offsets[chrom] = offset
        offset += max(r[1] for r in regions if r[0] == chrom)
        offset += max(offset // 100, 10 ** 6)
    total = offset

    for i, chrom in enumerate(chroms):
        if i % 2 == 1:
            starts = [r[1] for r in regions if r[0] == chrom]
            ax.axvspan(offsets[chrom] + starts[0], offsets[chrom] + starts[-1],
                       color="#F2F2F2", zorder=0)

    for label, value, color, style in (
        ("normal", 1.0, "#555555", "-"),
        ("het del (%s)" % thresholds["het_low"], thresholds["het_low"], "#E67E22", "--"),
        ("het dup (%s)" % thresholds["het_high"], thresholds["het_high"], "#3498DB", "--"),
        ("hom del (%s)" % thresholds["hom_low"], thresholds["hom_low"], "#E74C3C", ":"),
        ("hom dup (%s)" % thresholds["hom_high"], thresholds["hom_high"], "#8E44AD", ":"),
    ):
        ax.axhline(value, color=color, linestyle=style, linewidth=0.8, zorder=1, label=label)

    xs = [offsets[r[0]] + r[1] for r in regions]
    for advice, color in ADVICE_COLORS.items():
        ax.scatter([x for x, r in zip(xs, regions) if r[3] == advice],
                   [r[2] for r in regions if r[3] == advice],
                   s=9, color=color, label=advice, edgecolors="none", zorder=3)

    ax.plot(xs, running_median([r[2] for r in regions]),
            color="#222222", linewidth=1.0, zorder=4, label="running median")

    ticks, labels = [], []
    for chrom in chroms:
        chr_starts = [r[1] for r in regions if r[0] == chrom]
        ticks.append(offsets[chrom] + chr_starts[-1])
        labels.append(chrom[3:] if chrom.startswith("chr") else chrom)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_xlim(0, total)
    ratios = [r[2] for r in regions]
    y_max = min(max([1.8] + [r * 1.1 for r in ratios]), 5.0)
    ax.set_ylim(0, y_max)
    ax.set_ylabel("Normalised ratio")
    ax.set_title("CNV profile - %s" % sample, fontsize=11)
    ax.legend(loc="upper right", fontsize=6, ncol=3, framealpha=0.8)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)


def make_plots(plot_dir, prm_autosomes, prm_x, prm_y, thresholds):
    """Writes one PNG per sample, returns [(sample, png_path)]."""
    os.makedirs(plot_dir, exist_ok=True)
    samples = []
    for prm in (prm_autosomes, prm_x, prm_y):
        for coordinate in prm:
            for sample in prm[coordinate]:
                if sample not in samples:
                    samples.append(sample)
    images = []
    for sample in samples:
        regions = collect_sample_regions(prm_autosomes, sample)
        regions += collect_sample_regions(prm_x, sample)
        regions += collect_sample_regions(prm_y, sample)
        if not regions:
            continue
        out_png = os.path.join(plot_dir, "%s_cnv_profile.png" % sample)
        plot_sample(sample, regions, out_png, thresholds)
        images.append((sample, out_png))
    return images
