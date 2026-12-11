"""Generate teaching figures for positional information with NumPy and Matplotlib."""

from matplotlib.collections import LineCollection
from matplotlib.patches import Ellipse
import matplotlib.pyplot as plt
import numpy as np

from generate_story_figures import BLUE, DIRECTORY, GRAY, INK, ORANGE, PURPLE, TEAL
from generate_story_figures import save_figure, sigmoid


GENES = ("Hb", "Kr", "Kni", "Gt")
COLORS = (BLUE, ORANGE, TEAL, PURPLE)
AP = "Relative AP position $x/L$"


def gap_profiles(x):
    """Illustrative mean curves shared by the positional and expression-space views."""
    x = np.asarray(x)
    hb = sigmoid(22 * (.43 - x))
    kr = np.exp(-.5 * ((x - .52) / .12) ** 2)
    kni = .92 * np.exp(-.5 * ((x - .65) / .075) ** 2)
    gt = .83 * np.exp(-.5 * ((x - .25) / .09) ** 2) + .94 * np.exp(-.5 * ((x - .78) / .07) ** 2)
    return np.column_stack([hb, kr, kni, gt])


def maternal_to_gap():
    fig, (maternal, gaps) = plt.subplots(2, 1, figsize=(8.7, 5.7), sharex=True, layout="constrained")
    x = np.linspace(0, 1, 501)
    mark = .44
    concentration = np.exp(-x / .20)
    maternal.plot(x, concentration, color=INK, label="Bicoid")
    maternal.plot([.02, .15], [1.05, 1.05], color=PURPLE, linewidth=3, solid_capstyle="butt")
    maternal.text(.17, 1.05, "Anterior source of Bcd", va="center", color=PURPLE)
    maternal.text(.39, .73, "Other maternal inputs omitted", color=GRAY, fontsize=12)
    maternal.scatter(mark, np.exp(-mark / .20), zorder=3, color=INK)
    maternal.set(ylabel="Relative Bcd", title="A  |  A maternally supplied gradient", ylim=(0, 1.24))
    for name, color, profile, value in zip(GENES, COLORS, gap_profiles(x).T, gap_profiles([mark])[0]):
        gaps.plot(x, profile, color=color, label=name)
        gaps.scatter(mark, value, color=color, s=35, zorder=4, edgecolor="white", lw=.6)
    gaps.set(xlabel=AP + "   (0 anterior, 1 posterior)", ylabel="Relative expression",
             title="B  |  Illustrative normalized profiles", ylim=(0, 1.34))
    gaps.annotate(r"$\mathbf{g}(x_0)=(Hb,Kr,Kni,Gt)$", xy=(mark, .85), xytext=(.63, .95),
                  fontsize=12, color=INK, arrowprops=dict(arrowstyle="->", color=GRAY, lw=1))
    for ax in (maternal, gaps):
        ax.axvline(mark, color=GRAY, ls=":", lw=1.3)
        ax.set(xlim=(0, 1), yticks=[0, .5, 1])
    maternal.legend(loc="upper right")
    gaps.legend(ncol=4, loc="upper right")
    save_figure(fig, DIRECTORY, "15_maternal_to_gap")
    plt.close(fig)


def bicoid_dose_test():
    fig, (model, data) = plt.subplots(1, 2, figsize=(10.8, 5), layout="constrained")
    x = np.linspace(0, 1, 601)
    ell = .20
    k_threshold = np.exp(-.35 / ell)
    dosage = np.arange(1, 5)
    colors = (GRAY, BLUE, TEAL, ORANGE)
    styles = (":", "-", "-.", "--")
    for copies, color, style in zip(dosage, colors, styles):
        model.plot(x, copies / 2 * np.exp(-x / ell), color=color, ls=style, label=str(copies))
        edge = ell * np.log(copies / (2 * k_threshold))
        model.plot(edge, k_threshold, "o", color=color, markersize=5)
        model.vlines(edge, 0, k_threshold, color=color, linestyles=":", lw=1)
    model.axhline(k_threshold, color=GRAY, ls=":", lw=1.3)
    model.text(.66, k_threshold + .08, "Fixed threshold", fontsize=13, color=GRAY)
    model.set(xlim=(0, 1), ylim=(0, 2.12), xlabel=AP, ylabel=r"Bcd / WT anterior Bcd",
              title="A  |  Fixed-threshold model")
    model.legend(loc="upper right", title="Maternal copies", ncol=2)
    model.text(.43, 1.37, r"Amplitude $\propto$ copy number" + "\n" + r"$\lambda$ and $K$ fixed",
               color=GRAY, fontsize=12, linespacing=1.45)

    # A/B are read to the nearest ~1% EL from Fig. 6 after reversing its axis.
    # C/D use the approximate marker positions reported in the article text.
    equal_high = [.04, .20, .35, .38]
    equal_low = [.18, .35, .47, .49]
    eve_first = [.24, .32, .37, .41]
    head_fold = [.27, .35, .42, .45]
    for name, levels, color, marker, offset in [
        ("Equal stain A", equal_high, BLUE, "s", -.05),
        ("Equal stain B", equal_low, TEAL, "s", -.017),
        ("Eve stripe 1", eve_first, PURPLE, "^", .017),
        ("Head fold", head_fold, ORANGE, "o", .05),
    ]:
        data.scatter(dosage + offset, levels, color=color, label=name, marker=marker, s=34)
    data.set(xlim=(.82, 4.22), ylim=(0, .58), xticks=dosage, xlabel="Maternal bcd copies",
             ylabel=AP, title="B  |  Driever & Nüsslein-Volhard (1988)")
    data.legend(loc="upper left", fontsize=13)
    data.text(.96, .08, "Approximate positions", transform=data.transAxes,
              ha="right", color=GRAY, fontsize=12)
    data.grid(axis="y", alpha=.2)
    save_figure(fig, DIRECTORY, "16_bicoid_dose_test")
    plt.close(fig)


def noise_ellipse(ax, center, covariance, **style):
    values, axes = np.linalg.eigh(covariance)
    wide = axes[:, -1]
    angle = np.degrees(np.arctan2(wide[1], wide[0]))
    ellipse = Ellipse(center, 2 * np.sqrt(values[-1]), 2 * np.sqrt(values[0]), angle=angle, **style)
    ax.add_patch(ellipse)


def joint_expression_geometry():
    fig = plt.figure(figsize=(11.2, 7.9), layout="constrained")
    grid = fig.add_gridspec(2, 2)
    path, parallel, perpendicular, bars = [fig.add_subplot(grid[index]) for index in np.ndindex(2, 2)]
    x = np.linspace(.13, .77, 250)
    hk = gap_profiles(x)[:, :2]
    points = np.stack((hk[:-1], hk[1:]), axis=1)
    color_curve = LineCollection(points, cmap="viridis", linewidth=3)
    color_curve.set_array((x[:-1] + x[1:]) / 2)
    path.add_collection(color_curve)
    for pos in [.33, .44, .63]:
        center = gap_profiles([pos])[0, :2]
        noise_ellipse(path, center, .0064 * np.array([[1., .45], [.45, 1.]]),
                      edgecolor=GRAY, facecolor="none", lw=1.25)
        path.scatter(*center, s=19, color=INK, zorder=3)
    path.set(xlim=(-.12, 1.14), ylim=(-.06, 1.13), xlabel="Relative Hb expression",
             ylabel="Relative Kr expression", title="A  |  Position traces a curve in Hb–Kr space")
    toward_posterior = gap_profiles([.48, .55])[:, :2]
    path.annotate("", xy=toward_posterior[1], xytext=toward_posterior[0],
                  arrowprops=dict(arrowstyle="->", color=INK, lw=1.45))
    path.text(.48, .96, "Increasing AP position", fontsize=11, color=INK)
    path.text(.18, .06, r"Ellipse: $1\sigma$ along each principal axis", fontsize=10.5, color=GRAY)
    cb = fig.colorbar(color_curve, ax=path, pad=.02, fraction=.06, ticks=[.15, .35, .55, .75])
    cb.set_label("AP position $x/L$")
    covariance = .01 * np.array([[1., .8], [.8, 1.]])
    for ax, vector, title, color in [
        (parallel, (2, 2), "B  |  Shift along the noisy direction", ORANGE),
        (perpendicular, (2, -2), "C  |  Shift across the noisy direction", TEAL),
    ]:
        ax.axhline(0, lw=.85, color="#dce1e6")
        ax.axvline(0, lw=.85, color="#dce1e6")
        shift = np.array(vector) * .035
        for center in (np.zeros(2), shift):
            noise_ellipse(ax, center, covariance, edgecolor=color, facecolor=color, lw=1.6, alpha=.26)
            ax.scatter(*center, c=color, s=22)
        ax.annotate("", xy=shift, xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color=INK, lw=1.5))
        ax.set(xlim=(-.14, .22), ylim=(-.21, .22), xlabel=r"Change in $g_1$", ylabel=r"Change in $g_2$",
               title=title, xticks=(-.1, 0, .1, .2), yticks=(-.2, -.1, 0, .1, .2))
        ax.set_aspect("equal", adjustable="box")

    cases = [
        ("Gene 1 alone", (2,), np.array([[.01]]), GRAY),
        ("Independent", (2, 2), .01 * np.eye(2), BLUE),
        ("Both rise", (2, 2), covariance, ORANGE),
        ("Opposite slopes", (2, -2), covariance, TEAL),
        ("Redundant", (2, 1.6), covariance, PURPLE),
    ]
    labels, slopes, covariances, colors = zip(*cases)
    errors = [100 / np.sqrt(v @ np.linalg.solve(c, v))
              for v, c in zip(map(np.array, slopes), covariances)]
    bars.barh(labels, errors, color=colors, height=.62)
    for i, error in enumerate(errors):
        bars.text(error + .09, i, f"{error:.2f}%", va="center")
    bars.invert_yaxis()
    bars.set(xlim=(0, 6.6), xlabel="Local position error (% embryo length)",
             title=r"D  |  From $J_z=\mathbf{v}^{\mathsf{T}}C^{-1}\mathbf{v}$ to error")
    bars.grid(axis="x", alpha=.18)
    save_figure(fig, DIRECTORY, "17_joint_expression_geometry")
    plt.close(fig)


def instantaneous_stripe_motion():
    fig, (source, output) = plt.subplots(1, 2, figsize=(10.8, 4.65), sharey=True, layout="constrained")
    x = np.linspace(.30, .78, 501)
    time = np.linspace(0, 20, 301)
    center = .66 - .006 * time
    g = np.exp(-.5 * ((x[None, :] - center[:, None]) / .039) ** 2)
    y = (g > .60).astype(float)
    for ax, values, cmap, title, key in [
        (source, g, "viridis", "A  |  The current gap readout moves", "Relative input"),
        (output, y, "Greys", "B  |  Instantaneous threshold, no memory", "Output (off / on)"),
    ]:
        mesh = ax.pcolormesh(x, time, values, cmap=cmap, vmin=0, vmax=1, shading="nearest", rasterized=True)
        ax.axvline(.59, color=ORANGE, ls="--", lw=1.5)
        ax.axhline(10, color=BLUE, ls=":", lw=1.5)
        ax.set(title=title, xlabel=AP, xlim=(.30, .78), ylim=(0, 20))
        legend = fig.colorbar(mesh, ax=ax, fraction=.05, pad=.025, ticks=(0, .5, 1) if key == "Relative input" else (0, 1))
        legend.set_label(key)
    source.set_ylabel("Time (min)")
    save_figure(fig, DIRECTORY, "18_instantaneous_stripe_motion")
    plt.close(fig)


def decoder_walkthrough():
    fig = plt.figure(figsize=(10.8, 10.8), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=(1, 1, .67))
    training, test, posterior, heat = [fig.add_subplot(grid[index]) for index in np.ndindex(2, 2)]
    score = fig.add_subplot(grid[2, 1], sharex=heat)
    source = fig.add_subplot(grid[2, 0])
    source.axis("off")
    source.text(.5, .43, "1. Learn a wild-type reference\n"
                "2. Score one test position at a time\n"
                "3. Follow a reference stripe across the map",
                ha="center", va="center", linespacing=1.65, color=INK)
    reference = np.linspace(.15, .85, 351)
    offset = .08
    actual = reference + offset
    target = .62
    query = target + offset
    means = gap_profiles(reference)
    readings = gap_profiles(actual - offset)
    query_index = np.argmin(abs(actual - query))
    stripe_index = np.argmin(abs(reference - target))
    sd = .05
    log_likelihood = -.5 * np.sum(((means[:, None] - readings[None, :]) / sd) ** 2, axis=-1)
    log_likelihood -= np.max(log_likelihood, axis=0)
    density = np.exp(log_likelihood)
    density /= np.sum(density, axis=0) * (reference[1] - reference[0])

    for ax, positions, profiles, mark, title, label in [
        (training, reference, means, target, "A  |  Wild-type reference curves", r"Reference position $x^*/L$"),
        (test, actual, readings, query, "B  |  Read four values at a test position", r"Test position $x/L$"),
    ]:
        for name, color, profile in zip(GENES, COLORS, profiles.T):
            ax.plot(positions, profile, color=color, label=name)
            ax.scatter(mark, profile[stripe_index], color=color, edgecolor="white", lw=.7, s=49, zorder=3)
        ax.axvline(mark, color=GRAY, ls=":", lw=1.3)
        ax.set(title=title, xlabel=label, ylabel="Relative expression", ylim=(-.03, 1.24),
               xlim=(positions[0], positions[-1]))
    training.legend(loc="upper right", ncol=4)
    test.text(.27, .95, "Synthetic shift: +0.08L", transform=test.transAxes, color=GRAY, fontsize=12)
    posterior.text(.08, .86, r"$x/L=0.70\ \to\ x^*/L=0.62$",
                   transform=posterior.transAxes, color=ORANGE, fontsize=12)

    posterior.plot(reference, density[:, query_index], color=BLUE)
    posterior.axvline(target, color=ORANGE, ls="--", lw=1.5)
    posterior.set(xlim=(reference[0], reference[-1]), ylim=(0, None),
                  title="C  |  Posterior for the marked test position",
                  xlabel=r"Reference position $x^*/L$", ylabel="Probability density")
    mesh = heat.pcolormesh(actual, reference, density, shading="nearest", cmap="Blues", rasterized=True)
    heat.axhline(target, color=ORANGE, ls="--", lw=1.5)
    heat.axvline(query, color=ORANGE, ls=":", lw=1.5)
    heat.set(title="D  |  Repeat for every test position", ylabel=r"Reference position $x^*/L$",
             ylim=(reference[0], reference[-1]), xlim=(actual[0], actual[-1]))
    fig.colorbar(mesh, ax=heat, fraction=.047, pad=.03).set_label("Probability density")

    stripe = density[stripe_index]
    score.plot(actual, stripe / stripe.max(), color=ORANGE)
    score.axvline(query, color=ORANGE, ls=":", lw=1.5)
    score.set(title="E  |  Read the dashed row", xlabel=r"Test position $x/L$", ylabel="Relative stripe score",
              ylim=(0, 1.1))
    save_figure(fig, DIRECTORY, "19_decoder_walkthrough")
    plt.close(fig)


def observed_gap_dynamics():
    # FlyEx subset published in Perkins et al. (2006), Dataset S1.
    # Time begins at nc13 in the source. Unitless fluorescence on a 0.01L grid.
    records = np.loadtxt(DIRECTORY / "perkins_2006_gap_profiles.csv", delimiter=",", skiprows=1)
    stages = records.reshape(-1, 58, 6)
    times, x = stages[:, 0, 0], stages[0, :, 1]
    fig, axes = plt.subplots(2, 3, figsize=(11, 5.8), layout="constrained")
    stages_shown = (0, 2, 5, 7)
    colors = (BLUE, PURPLE, TEAL, ORANGE)
    styles = ("-", "--", "-.", ":")
    boundary = []
    for stage in stages:
        profile = stage[:, 3]
        half = profile.max() / 2
        index = np.flatnonzero(
            (profile[:-1] >= half) & (profile[1:] < half) & (np.arange(x.size - 1) >= profile.argmax())
        )[0]
        interval = slice(index, index + 2)
        boundary.append(np.interp(half, profile[interval][::-1], x[interval][::-1]))

    for index, (ax, gene) in enumerate(zip(axes.flat, GENES)):
        for stage_index, color, style in zip(stages_shown, colors, styles):
            profile = stages[stage_index, :, 2 + index]
            ax.plot(x, profile, color=color, ls=style, label=f"{times[stage_index]:.0f}")
            if gene == "Kr":
                ax.scatter(boundary[stage_index], profile.max() / 2, color=color, s=23, zorder=3)
                if stage_index == 2:
                    ax.hlines(profile.max() / 2, x[0], boundary[stage_index], color=color, lw=1, ls=":")
                    ax.vlines(boundary[stage_index], 0, profile.max() / 2, color=color, lw=1, ls=":")
                    ax.annotate("Half maximum", xy=(boundary[stage_index], profile.max() / 2), xytext=(.63, 150),
                                fontsize=10, color=color,
                                arrowprops=dict(arrowstyle="->", lw=1, color=color))
        ax.set(xlim=(.35, .92), ylim=(0, 245), xticks=(.4, .6, .8), title=f"{chr(65 + index)}  |  {gene}",
               xlabel=AP, ylabel="Relative fluorescence" if index in (0, 3) else None)

    legend = axes[1, 1]
    legend.axis("off")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    legend.legend(handles, labels, loc="center", title="Minutes since nc13 began", ncol=2)

    trajectory = axes[1, 2]
    trajectory.plot(times, boundary, "o-", color=INK, lw=1.5, ms=4)
    for stage_index, color in zip(stages_shown, colors):
        trajectory.scatter(times[stage_index], boundary[stage_index], color=color, s=23, zorder=3)
    trajectory.set(title="E  |  Posterior Kr boundary", xlabel="Minutes since nc13 began",
                   ylabel=r"Half-height position $x/L$", ylim=(.558, .649), xticks=(24, 37, 49, 62))
    trajectory.grid(axis="y", alpha=.2)
    save_figure(fig, DIRECTORY, "20_observed_gap_dynamics")
    plt.close(fig)


def bicoid_precision_comparison():
    fig, (summary, sampling) = plt.subplots(1, 2, figsize=(11.4, 4.4), layout="constrained")
    # Orders of magnitude reported by Gregor et al. (2007), Sections 1–4.
    labels = ["Bcd difference\nbetween neighbors", "Hb readout near\nthe threshold",
              "Bcd variation\nacross embryos"]
    summary.scatter([10, 10], [0, 1], c=[BLUE, TEAL], zorder=3, s=55)
    summary.hlines(2, 10, 20, color=PURPLE, lw=4, zorder=3)
    summary.scatter([10, 20], [2, 2], color=PURPLE, s=32, zorder=3)
    summary.set(yticks=(0, 1, 2), yticklabels=labels, ylim=(2.55, -.55),
                xlim=(0, 24), xticks=(0, 5, 10, 15, 20),
                xlabel="Approximate Bcd concentration scale (%)",
                title="A  |  Reported experimental scales")
    summary.grid(axis="x", alpha=.16)
    summary.text(15.4, 1.77, "Reported range", ha="center", color=PURPLE, fontsize=11)

    time = np.geomspace(1, 240, 301)
    error = 100 * np.sqrt(70 / (60 * time))
    sampling.loglog(time, error, color=ORANGE, label="Single-target diffusion estimate")
    sampling.axhline(10, color=GRAY, lw=1, ls=":")
    sampling.scatter([3, 7000/60], [100*np.sqrt(70/180), 10], s=35, color=ORANGE, zorder=4)
    sampling.annotate("3 min", (3, 100*np.sqrt(70/180)), xytext=(8, 9),
                      textcoords="offset points", color=ORANGE, fontsize=11)
    sampling.annotate(r"$\approx117$ min", (7000/60, 10), xytext=(-64, -17),
                      textcoords="offset points", color=ORANGE, fontsize=11)
    sampling.set(xlim=(1, 240), ylim=(6, 130), xticks=[1, 3, 10, 30, 120],
                 xticklabels=["1", "3", "10", "30", "120"], yticks=[10, 30, 100],
                 yticklabels=["10", "30", "100"], xlabel="Sampling time (min)",
                 ylabel="Predicted fractional error (%)", title="B  |  Counting molecules takes time")
    sampling.legend(loc="upper right", fontsize=11)
    sampling.grid(alpha=.16)
    save_figure(fig, DIRECTORY, "21_bicoid_precision_comparison")
    plt.close(fig)


if __name__ == "__main__":
    maternal_to_gap()
    bicoid_dose_test()
    joint_expression_geometry()
    instantaneous_stripe_motion()
    decoder_walkthrough()
    observed_gap_dynamics()
    bicoid_precision_comparison()
