import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from pathlib import Path

FIG_DIR = Path(r"C:\Nature\output\figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    HAS_CARTOPY = True
except ImportError:
    HAS_CARTOPY = False
    print("Cartopy not installed - using simple scatter map")

EQ_LAT, EQ_LON = 38.297, 142.373

c_east  = "#0072B2"
c_south = "#E69F00"
c_jeju  = "#009E73"
c_west  = "#D55E00"
c_eq    = "#CC0000"

station_list = [
    ( 1, "Sokcho",     38.204, 128.597, "East",  c_east),
    ( 2, "Mukho",      37.548, 129.119, "East",  c_east),
    ( 3, "Ulleungdo",  37.489, 130.916, "East",  c_east),
    ( 4, "Hupo",       36.674, 129.456, "East",  c_east),
    ( 5, "Wangdolcho", 36.710, 129.740, "East",  c_east),
    ( 6, "Busan",      35.096, 129.035, "South", c_south),
    ( 7, "Geojedo",    34.801, 128.699, "South", c_south),
    ( 8, "Tongyeong",  34.827, 128.434, "South", c_south),
    ( 9, "Yeosu",      34.747, 127.765, "South", c_south),
    (10, "Geomundo",   34.028, 127.308, "South", c_south),
    (11, "Jeju",       33.527, 126.543, "Jeju",  c_jeju),
    (12, "Seogwipo",   33.240, 126.561, "Jeju",  c_jeju),
    (13, "Moseulpo",   33.214, 126.251, "Jeju",  c_jeju),
    (14, "Chujado",    33.961, 126.300, "West",  c_west),
    (15, "Jindo",      34.377, 126.308, "West",  c_west),
    (16, "Heuksando",  34.684, 125.435, "West",  c_west),
]

fig_width_in  = 183 / 25.4
fig_height_in = 130 / 25.4

if HAS_CARTOPY:
    fig = plt.figure(figsize=(fig_width_in, fig_height_in))
    ax = fig.add_subplot(1, 1, 1, projection=ccrs.PlateCarree())
    ax.set_extent([124, 146, 30, 42], crs=ccrs.PlateCarree())

    ax.add_feature(cfeature.LAND, facecolor="#f0f0f0", edgecolor="black", linewidth=0.5)
    ax.add_feature(cfeature.OCEAN, facecolor="#e8f4f8")
    ax.add_feature(cfeature.COASTLINE, linewidth=0.5)
    ax.add_feature(cfeature.BORDERS, linewidth=0.3, linestyle="--")

    gl = ax.gridlines(draw_labels=True, linewidth=0.3, color="gray", alpha=0.5, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 6, "family": "Arial"}
    gl.ylabel_style = {"size": 6, "family": "Arial"}

    ax.plot(EQ_LON, EQ_LAT, marker="*", color=c_eq, markersize=16,
            transform=ccrs.PlateCarree(), zorder=10,
            markeredgecolor="black", markeredgewidth=0.5)
    ax.annotate("Mw 9.0", (EQ_LON, EQ_LAT), xytext=(6, 6),
                textcoords="offset points", fontsize=6, fontfamily="Arial",
                fontweight="bold", color=c_eq)

    for num, name, lat, lon, coast, color in station_list:
        ax.plot(lon, lat, "o", color=color, markersize=10,
                transform=ccrs.PlateCarree(),
                markeredgecolor="black", markeredgewidth=0.5, zorder=8)
        ax.text(lon, lat, str(num), transform=ccrs.PlateCarree(),
                fontsize=5, fontfamily="Arial", fontweight="bold",
                color="white", ha="center", va="center", zorder=9)
        ax.plot([lon, EQ_LON], [lat, EQ_LAT], "--", color=color,
                linewidth=0.3, alpha=0.3, transform=ccrs.PlateCarree())

    ax.text(134, 38.5, "East Sea", fontsize=8,
            fontstyle="italic", fontfamily="Arial", ha="center",
            color="#444444", transform=ccrs.PlateCarree())
    ax.text(140, 33.5, "Pacific\nOcean", fontsize=6,
            fontstyle="italic", fontfamily="Arial", ha="center",
            color="#555555", transform=ccrs.PlateCarree())

    scale_lon = 125.0
    scale_lat = 30.6
    scale_km = 200
    scale_deg = scale_km / (111.32 * np.cos(np.radians(scale_lat)))
    ax.plot([scale_lon, scale_lon + scale_deg], [scale_lat, scale_lat],
            "k-", linewidth=2, transform=ccrs.PlateCarree())
    for x in [scale_lon, scale_lon + scale_deg]:
        ax.plot([x, x], [scale_lat - 0.15, scale_lat + 0.15],
                "k-", linewidth=1, transform=ccrs.PlateCarree())
    ax.text(scale_lon + scale_deg / 2, scale_lat - 0.45,
            f"{scale_km} km", ha="center", fontsize=5,
            fontfamily="Arial", transform=ccrs.PlateCarree())

    na_lon, na_lat = 145.0, 39.5
    ax.annotate("", xy=(na_lon, na_lat + 0.8), xytext=(na_lon, na_lat),
                arrowprops=dict(arrowstyle="->", color="black", lw=1.5),
                transform=ccrs.PlateCarree())
    ax.text(na_lon, na_lat + 1.0, "N", ha="center", va="bottom",
            fontsize=7, fontfamily="Arial", fontweight="bold",
            transform=ccrs.PlateCarree())

    # ── 스테이션 번호 레전드: 색상 레전드 바로 위, 너비 통일 ──
    station_legend_text = "\n".join(
        [f"{num:>2d}  {name:<11s}" for num, name, lat, lon, coast, color in station_list]
    )
    props = dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray",
                 alpha=0.95, linewidth=0.5)
    ax.text(0.99, 0.15, station_legend_text, transform=ax.transAxes,
            fontsize=4.5, fontfamily="monospace", verticalalignment="bottom",
            horizontalalignment="right", bbox=props, linespacing=1.4)

    legend_elements = [
        mpatches.Patch(facecolor=c_east,  edgecolor="black", linewidth=0.3, label="East Sea"),
        mpatches.Patch(facecolor=c_south, edgecolor="black", linewidth=0.3, label="South Sea"),
        mpatches.Patch(facecolor=c_jeju,  edgecolor="black", linewidth=0.3, label="Jeju"),
        mpatches.Patch(facecolor=c_west,  edgecolor="black", linewidth=0.3, label="West Sea"),
    ]
    ax.legend(handles=legend_elements, loc="lower right", fontsize=5,
              frameon=True, framealpha=0.95, edgecolor="gray",
              fancybox=False, borderpad=0.5)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig01_map.pdf", dpi=600, bbox_inches="tight")
    fig.savefig(FIG_DIR / "fig01_map.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print("Saved: fig01_map.pdf and fig01_map.png")

else:
    fig, ax = plt.subplots(figsize=(fig_width_in, fig_height_in))

    ax.plot(EQ_LON, EQ_LAT, "*", color=c_eq, markersize=16,
            markeredgecolor="black", markeredgewidth=0.5, zorder=10)
    ax.annotate("Mw 9.0", (EQ_LON, EQ_LAT), xytext=(6, 6),
                textcoords="offset points", fontsize=6,
                fontfamily="Arial", fontweight="bold", color=c_eq)

    for num, name, lat, lon, coast, color in station_list:
        ax.plot(lon, lat, "o", color=color, markersize=10,
                markeredgecolor="black", markeredgewidth=0.5, zorder=8)
        ax.text(lon, lat, str(num), fontsize=5, fontfamily="Arial",
                fontweight="bold", color="white",
                ha="center", va="center", zorder=9)
        ax.plot([lon, EQ_LON], [lat, EQ_LAT], "--", color=color,
                linewidth=0.3, alpha=0.3)

    ax.set_xlim(124, 146)
    ax.set_ylim(30, 42)
    ax.set_xlabel("Longitude (°E)", fontsize=7, fontfamily="Arial")
    ax.set_ylabel("Latitude (°N)", fontsize=7, fontfamily="Arial")
    ax.tick_params(labelsize=6)
    ax.set_aspect("equal")
    ax.grid(True, alpha=0.3, linewidth=0.3)

    ax.text(134, 38.5, "East Sea", fontsize=8, fontstyle="italic",
            fontfamily="Arial", ha="center", color="#444444")

    scale_lon = 125.0
    scale_lat = 30.6
    scale_km = 200
    scale_deg = scale_km / (111.32 * np.cos(np.radians(scale_lat)))
    ax.plot([scale_lon, scale_lon + scale_deg], [scale_lat, scale_lat],
            "k-", linewidth=2)
    ax.text(scale_lon + scale_deg / 2, scale_lat - 0.4,
            f"{scale_km} km", ha="center", fontsize=5, fontfamily="Arial")

    ax.annotate("", xy=(145, 40.3), xytext=(145, 39.5),
                arrowprops=dict(arrowstyle="->", color="black", lw=1.5))
    ax.text(145, 40.5, "N", ha="center", va="bottom",
            fontsize=7, fontfamily="Arial", fontweight="bold")

    # ── 스테이션 번호 레전드: 색상 레전드 바로 위, 너비 통일 ──
    station_legend_text = "\n".join(
        [f"{num:>2d}  {name:<11s}" for num, name, lat, lon, coast, color in station_list]
    )
    props = dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="gray",
                 alpha=0.95, linewidth=0.5)
    ax.text(0.98, 0.38, station_legend_text, transform=ax.transAxes,
            fontsize=4.5, fontfamily="monospace", verticalalignment="bottom",
            horizontalalignment="right", bbox=props, linespacing=1.4)

    legend_elements = [
        mpatches.Patch(facecolor=c_east,  edgecolor="black", linewidth=0.3, label="East Sea"),
        mpatches.Patch(facecolor=c_south, edgecolor="black", linewidth=0.3, label="South Sea"),
        mpatches.Patch(facecolor=c_jeju,  edgecolor="black", linewidth=0.3, label="Jeju"),
        mpatches.Patch(facecolor=c_west,  edgecolor="black", linewidth=0.3, label="West Sea"),
    ]
    ax.legend(handles=legend_elements, loc="lower right", fontsize=5,
              frameon=True, framealpha=0.95, edgecolor="gray")

    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig01_map.png", dpi=600, bbox_inches="tight")
    plt.close(fig)
    print("Saved: fig01_map.png (without cartopy)")
