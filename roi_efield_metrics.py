#!/usr/bin/env python3
"""ROI electric-field metrics: E_normal, |E| and percentage outward current.

For each ROI the script reports, on the grey-matter cortical surface
(triangle tags 5003 = left and 7003 = right hemisphere):
  - E_normal_mean : area-weighted mean of the signed normal component (V/m)
  - E_mag_mean    : area-weighted mean of the field magnitude |E| (V/m)
  - pct_outward   : percentage of the ROI cortical surface area where
                    E_normal < 0 (outward current, field leaving the cortex,
                    predominant under cathodes). E_normal > 0 is inward.

The value of a triangle is the mean of its three node values, and means and
percentages are weighted by triangle area.

Inputs
------
--mesh   Cortical surface mesh with the fields. Either the central-surface
         overlay written by SimNIBS when map_to_surf is on
         (subject_overlays/*_scalar_central.msh, fields E_normal and E_magn),
         or a view mesh that stores the same fields on the central surface
         (fields E_normal and magnE).

ROIs (any number, combined in one run)
--clusters-pos  Gmsh .pos file with ROI surface patches, e.g. the overlap
                clusters. Each triangle carries a scalar code; --cluster-codes
                maps codes to ROI names. The patch triangles are drawn about
                0.8 mm outside the cortex, so each patch corner is matched to
                the nearest grey-matter surface node.
--mask NAME=FILE
                NIfTI ROI mask in subject (SimNIBS / scanner) space. A
                grey-matter triangle belongs to the ROI when its centroid lies
                in a mask voxel >= --mask-threshold.
--mni-mask NAME=FILE
                NIfTI ROI mask in MNI space (e.g. space-MNI / spm152). It is
                warped to subject space with the charm deformation
                <m2m>/toMNI/Conform2MNI_nonl.nii.gz: each subject-space voxel
                looks up its MNI coordinate, the mask is sampled there with
                linear interpolation and thresholded at --mask-threshold.
                Requires --m2m.

Usage
-----
    simnibs_python roi_efield_metrics.py --mesh sim/subject_overlays/sub-01_TDCS_1_scalar_central.msh \
        --clusters-pos clusters.pos --cluster-codes 2=L_cluster,1=R_cluster \
        --m2m m2m_sub-01 --mni-mask L_MRS=masks/L_space-spm152_mask.nii.gz \
        --output roi_metrics.csv
"""

from __future__ import annotations

import argparse
import csv
import re
import sys

import numpy as np

GM_SURFACE_TAGS = (5003, 7003)   # left and right grey-matter surface
DEFAULT_CLUSTER_CODES = "2=L_cluster,1=R_cluster"


def load_surface(mesh_path):
    """Return GM triangles with node coordinates, areas, E_normal and |E|."""
    from simnibs.mesh_tools.mesh_io import read_msh

    mesh = read_msh(mesh_path)
    fields = {f.field_name: np.asarray(f.value) for f in mesh.nodedata}
    if "E_normal" not in fields:
        raise SystemExit(f"{mesh_path} has no E_normal field. Fields: {sorted(fields)}")
    mag_name = next((n for n in ("magnE", "E_magn", "normE") if n in fields), None)
    if mag_name is None:
        raise SystemExit(f"{mesh_path} has no magnitude field (magnE / E_magn).")

    triangles_all = mesh.elm.elm_type == 2
    tags = np.asarray(mesh.elm.tag1)[triangles_all]
    tri = np.asarray(mesh.elm.node_number_list)[triangles_all][:, :3] - 1
    gm = np.isin(tags, GM_SURFACE_TAGS)
    if not np.any(gm):
        # Surface overlays may not keep the GM tags; fall back to nodes with a finite E_normal.
        finite = np.isfinite(fields["E_normal"].ravel())
        gm = np.all(finite[tri], axis=1)
    tri = tri[gm]

    coords = np.asarray(mesh.nodes.node_coord)
    e_normal = fields["E_normal"].ravel()
    e_mag = fields[mag_name].ravel()
    points = coords[tri]
    area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
    return {
        "coords": coords,
        "tri": tri,
        "centroids": points.mean(axis=1),
        "area": area,
        "tri_normal": e_normal[tri].mean(axis=1),
        "tri_mag": e_mag[tri].mean(axis=1),
        "e_normal_nodes": e_normal,
    }


def metrics(surface, selected, roi_name, source):
    area = surface["area"][selected]
    if area.size == 0 or area.sum() <= 0:
        print(f"WARNING: ROI {roi_name} contains no grey-matter triangles.", file=sys.stderr)
        return {"roi": roi_name, "source": source, "n_triangles": 0, "area_mm2": 0.0,
                "E_normal_mean": np.nan, "E_mag_mean": np.nan, "pct_outward": np.nan}
    en = surface["tri_normal"][selected]
    em = surface["tri_mag"][selected]
    return {
        "roi": roi_name,
        "source": source,
        "n_triangles": int(area.size),
        "area_mm2": float(area.sum()),
        "E_normal_mean": float(np.sum(en * area) / np.sum(area)),
        "E_mag_mean": float(np.sum(em * area) / np.sum(area)),
        "pct_outward": float(100.0 * np.sum(area[en < 0]) / np.sum(area)),
    }


def read_clusters_pos(path):
    """Read Gmsh ST triangles and their scalar code from a .pos file."""
    text = open(path, encoding="utf-8", errors="replace").read()
    patches = {}
    pattern = r"ST\(([^)]*)\)\s*\{\s*([-+0-9.eE]+)\s*,"
    for match in re.finditer(pattern, text):
        values = np.array([float(v) for v in match.group(1).split(",")])
        if values.size != 9:
            continue
        code = int(round(float(match.group(2))))
        patches.setdefault(code, []).append(values.reshape(3, 3))
    if not patches:
        raise SystemExit(f"No triangles found in {path}")
    return {code: np.array(tris) for code, tris in patches.items()}


def cluster_rows(mesh_path, surface, pos_path, code_names):
    """Metrics for each patch code in a Gmsh .pos file.

    Each corner of each patch triangle is matched to the nearest grey-matter
    surface node; the triangle value is the mean of its three matched nodes.
    """
    from scipy.spatial import cKDTree
    from simnibs.mesh_tools.mesh_io import read_msh

    mesh = read_msh(mesh_path)
    fields = {f.field_name: np.asarray(f.value).ravel() for f in mesh.nodedata}
    mag = fields[next(n for n in ("magnE", "E_magn", "normE") if n in fields)]

    coords = surface["coords"]
    en = surface["e_normal_nodes"]
    cortex = np.unique(surface["tri"])
    cortex = cortex[np.isfinite(en[cortex])]
    tree = cKDTree(coords[cortex])

    rows = []
    for code, triangles in sorted(read_clusters_pos(pos_path).items()):
        name = code_names.get(code, f"code_{code}")
        _, index = tree.query(triangles.reshape(-1, 3))
        matched = cortex[index].reshape(-1, 3)
        tri_en = en[matched].mean(axis=1)
        tri_mag = mag[matched].mean(axis=1)
        area = 0.5 * np.linalg.norm(
            np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]), axis=1
        )
        rows.append({
            "roi": name,
            "source": pos_path,
            "n_triangles": int(area.size),
            "area_mm2": float(area.sum()),
            "E_normal_mean": float(np.sum(tri_en * area) / np.sum(area)),
            "E_mag_mean": float(np.sum(tri_mag * area) / np.sum(area)),
            "pct_outward": float(100.0 * np.sum(area[tri_en < 0]) / np.sum(area)),
        })
    return rows


def parse_named(items):
    parsed = []
    for item in items or []:
        if "=" not in item:
            raise SystemExit(f"Expected NAME=FILE, got: {item}")
        name, path = item.split("=", 1)
        parsed.append((name.strip(), path.strip()))
    return parsed


def sample_volume_at_points(image, points_world, order):
    from scipy.ndimage import map_coordinates

    ijk = np.linalg.inv(image.affine) @ np.vstack([points_world.T, np.ones(len(points_world))])
    data = np.asarray(image.dataobj, dtype=float)
    return map_coordinates(data, ijk[:3], order=order, mode="constant", cval=0.0)


def subject_mask_values(mask_path, centroids):
    import nibabel as nib

    return sample_volume_at_points(nib.load(mask_path), centroids, order=0)


def mni_mask_in_subject_space(mask_path, m2m, centroids):
    """Sample an MNI-space mask at subject-space points through Conform2MNI_nonl."""
    import os

    import nibabel as nib

    deform_path = os.path.join(m2m, "toMNI", "Conform2MNI_nonl.nii.gz")
    if not os.path.isfile(deform_path):
        raise SystemExit(f"Deformation not found: {deform_path}")
    deform = nib.load(deform_path)
    d = np.asarray(deform.dataobj, dtype=float)
    if d.ndim == 5 and d.shape[3] == 1:
        d = d[:, :, :, 0, :]
    if d.ndim != 4 or d.shape[3] != 3:
        raise SystemExit(f"Unexpected deformation shape {d.shape} in {deform_path}")

    # Subject-space voxel coordinates of the triangle centroids.
    ijk = np.linalg.inv(deform.affine) @ np.vstack([centroids.T, np.ones(len(centroids))])
    from scipy.ndimage import map_coordinates

    mni_xyz = np.vstack([map_coordinates(d[..., k], ijk[:3], order=1, mode="nearest") for k in range(3)]).T
    return sample_volume_at_points(nib.load(mask_path), mni_xyz, order=1)


def build_parser():
    p = argparse.ArgumentParser(description="ROI E_normal, |E| and percentage outward current.")
    p.add_argument("--mesh", required=True, help="Central cortical surface mesh with E_normal and |E|.")
    p.add_argument("--clusters-pos", action="append", default=[], help="Gmsh .pos file with ROI patches.")
    p.add_argument("--cluster-codes", default=DEFAULT_CLUSTER_CODES,
                   help=f"Comma-separated code=name pairs (default: {DEFAULT_CLUSTER_CODES}).")
    p.add_argument("--mask", action="append", default=[], help="NAME=FILE subject-space NIfTI mask.")
    p.add_argument("--mni-mask", action="append", default=[], help="NAME=FILE MNI-space NIfTI mask.")
    p.add_argument("--m2m", default=None, help="charm head model folder (needed for --mni-mask).")
    p.add_argument("--mask-threshold", type=float, default=0.5, help="Mask inclusion threshold (default: 0.5).")
    p.add_argument("--output", default=None, help="Output CSV (default: print only).")
    return p


def main():
    args = build_parser().parse_args()
    if not (args.clusters_pos or args.mask or args.mni_mask):
        raise SystemExit("Give at least one ROI: --clusters-pos, --mask or --mni-mask.")
    if args.mni_mask and not args.m2m:
        raise SystemExit("--mni-mask requires --m2m.")

    surface = load_surface(args.mesh)
    results = []

    code_names = {}
    for pair in args.cluster_codes.split(","):
        if "=" in pair:
            code, name = pair.split("=", 1)
            code_names[int(code)] = name.strip()

    for pos_path in args.clusters_pos:
        for out in cluster_rows(args.mesh, surface, pos_path, code_names):
            print_row(out)
            results.append(out)

    for name, path in parse_named(args.mask):
        values = subject_mask_values(path, surface["centroids"])
        out = metrics(surface, values >= args.mask_threshold, name, path)
        print_row(out)
        results.append(out)

    for name, path in parse_named(args.mni_mask):
        values = mni_mask_in_subject_space(path, args.m2m, surface["centroids"])
        out = metrics(surface, values >= args.mask_threshold, name, path)
        print_row(out)
        results.append(out)

    if args.output:
        fields = ["roi", "source", "n_triangles", "area_mm2", "E_normal_mean", "E_mag_mean", "pct_outward"]
        with open(args.output, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for row in results:
                writer.writerow(row)
        print(f"Wrote {args.output}")


def print_row(row):
    print(
        f"{row['roi']:16s} n={row['n_triangles']:6d} area={row['area_mm2']:8.1f} mm2  "
        f"E_normal={row['E_normal_mean']:+.4f}  |E|={row['E_mag_mean']:.4f}  "
        f"outward={row['pct_outward']:.1f}%"
    )


if __name__ == "__main__":
    main()
