from typing import List
from .seismic_is1893 import StoreySeismicRow
from .frame_stiffness import DriftRow


def write_seismic_drift_svg(seis_rows: List[StoreySeismicRow],
                            drift_x: List[DriftRow],
                            drift_z: List[DriftRow],
                            out_path: str) -> None:
    w, h = 820, 420
    # Two side-by-side panels: Left = Storey Shear (kN), Right = Inter-Storey Drift Ratio
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="25" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="15" font-weight="bold" fill="#1f2937">IS 1893:2016 Zone III Storey Shear &amp; Inter-Storey Drift Profile</text>',
    ]

    ys = [r.elevation_m for r in seis_rows]
    y_min, y_max = 0.0, max(ys) + 1.5

    # Panel 1: Storey Shear (x=65..365)
    p1_l, p1_r, mt, mb = 70, 385, 50, 55
    p1_w, ph = p1_r - p1_l, h - mt - mb
    vx_max = max(r.storey_shear_x_kn for r in seis_rows) * 1.26

    def sx1(v):
        return p1_l + (v / vx_max) * p1_w

    def sy(elev):
        return mt + (1.0 - (elev - y_min) / (y_max - y_min)) * ph

    for r in seis_rows:
        yy = sy(r.elevation_m)
        lines.append(f'<line x1="{p1_l}" y1="{yy:.1f}" x2="{p1_r}" y2="{yy:.1f}" stroke="#e5e7eb"/>')
        lines.append(f'<text x="{p1_l-6}" y="{yy+4:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="10" fill="#4b5563">{r.elevation_m:.1f}m</text>')

    lines.append(f'<rect x="{p1_l}" y="{mt}" width="{p1_w}" height="{ph}" fill="none" stroke="#374151"/>')
    lines.append(f'<text x="{p1_l+p1_w/2:.1f}" y="{h-15}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="11" fill="#111827">Storey Shear V (kN)</text>')
    lines.append(f'<text x="18" y="{mt+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 18 {mt+ph/2:.1f})" font-family="Helvetica,Arial,sans-serif" font-size="11" fill="#111827">Elevation (m)</text>')

    bar_h = 18
    for r in seis_rows:
        yy = sy(r.elevation_m) - bar_h / 2.0
        bw = (r.storey_shear_x_kn / vx_max) * p1_w
        lines.append(f'<rect x="{p1_l}" y="{yy:.1f}" width="{bw:.1f}" height="{bar_h}" fill="#3b82f6" fill-opacity="0.82"/>')
        lines.append(f'<text x="{p1_l + bw + 4:.1f}" y="{yy + 13:.1f}" font-family="Helvetica,Arial,sans-serif" font-size="10" fill="#1e3a8a">{r.storey_shear_x_kn:.0f} kN</text>')

    # Panel 2: Drift Ratio (x=475..785)
    p2_l, p2_r = 475, 790
    p2_w = p2_r - p2_l
    dr_max = 0.0045

    def sx2(dr):
        return p2_l + (dr / dr_max) * p2_w

    for tick in [0.0, 0.001, 0.002, 0.003, 0.004]:
        xx = sx2(tick)
        lines.append(f'<line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{h-mb}" stroke="#e5e7eb"/>')
        lines.append(f'<text x="{xx:.1f}" y="{h-mb+16}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10" fill="#4b5563">{tick:.3f}</text>')

    for r in drift_x:
        yy = sy(r.elevation_m)
        lines.append(f'<line x1="{p2_l}" y1="{yy:.1f}" x2="{p2_r}" y2="{yy:.1f}" stroke="#e5e7eb"/>')

    lines.append(f'<rect x="{p2_l}" y="{mt}" width="{p2_w}" height="{ph}" fill="none" stroke="#374151"/>')
    lines.append(f'<text x="{p2_l+p2_w/2:.1f}" y="{h-15}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="11" fill="#111827">Inter-Storey Drift Ratio (Delta / h)</text>')

    # IS 1893 limit = 0.004
    x_lim = sx2(0.004)
    lines.append(f'<line x1="{x_lim:.1f}" y1="{mt}" x2="{x_lim:.1f}" y2="{h-mb}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,4"/>')
    lines.append(f'<text x="{x_lim-4:.1f}" y="{mt+14}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="10" fill="#dc2626">IS 1893 Limit = 0.004</text>')

    pts_x = " ".join(f"{sx2(d.drift_ratio):.1f},{sy(d.elevation_m):.1f}" for d in drift_x)
    pts_z = " ".join(f"{sx2(d.drift_ratio):.1f},{sy(d.elevation_m):.1f}" for d in drift_z)
    lines.append(f'<polyline fill="none" stroke="#059669" stroke-width="2.2" points="{pts_x}"/>')
    lines.append(f'<polyline fill="none" stroke="#d97706" stroke-width="2.2" stroke-dasharray="4,2" points="{pts_z}"/>')
    for d in drift_x:
        lines.append(f'<circle cx="{sx2(d.drift_ratio):.1f}" cy="{sy(d.elevation_m):.1f}" r="3.2" fill="#059669"/>')
    for d in drift_z:
        lines.append(f'<circle cx="{sx2(d.drift_ratio):.1f}" cy="{sy(d.elevation_m):.1f}" r="3.0" fill="#d97706"/>')

    # Legend in Panel 2 (clear white space between 0.002 and 0.0037)
    lx, ly = sx2(0.0021), mt + 36
    lines.append(f'<rect x="{lx:.1f}" y="{ly}" width="112" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#d1d5db"/>')
    lines.append(f'<line x1="{lx+8:.1f}" y1="{ly+14}" x2="{lx+26:.1f}" y2="{ly+14}" stroke="#059669" stroke-width="2.2"/>')
    lines.append(f'<text x="{lx+32:.1f}" y="{ly+18}" font-family="Helvetica,Arial,sans-serif" font-size="10" fill="#111827">EQ-X Drift</text>')
    lines.append(f'<line x1="{lx+8:.1f}" y1="{ly+31}" x2="{lx+26:.1f}" y2="{ly+31}" stroke="#d97706" stroke-width="2.2" stroke-dasharray="4,2"/>')
    lines.append(f'<text x="{lx+32:.1f}" y="{ly+35}" font-family="Helvetica,Arial,sans-serif" font-size="10" fill="#111827">EQ-Z Drift</text>')

    lines.append("</svg>")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
