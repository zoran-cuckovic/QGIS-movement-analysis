# -*- coding: utf-8 -*-
"""
Created on Sat May 23 19:03:14 2026

@author: M1403
"""
import numpy as np
from numba import njit

from qgis.core import QgsGeometry, QgsFeature, QgsPointXY

from qgis.core import (
    QgsVectorLayer,
    QgsField,
    QgsFields,
    QgsVectorFileWriter,
    QgsWkbTypes,
    QgsProject,
    QgsCoordinateReferenceSystem
)

from PyQt6.QtCore import QVariant


def get_window(p1, p2, shape, padding=0, min_ratio=None):
    """
    Return slice objects to extract a rectangular window from a 2D array
    NUMPY ORDER (y, x) !
    that contains the line from p1 to p2, with optional padding and aspect ratio correction.

    Parameters:
        p1, p2    : (row, col) coordinates (i.e., (y, x))
        shape     : (rows, cols) of the array to constrain clipping
        padding   : extra pixels around the window
        min_ratio : enforce min(width / height) or min(height / width)

    Returns:
        Tuple of slices: (row_slice, col_slice)
    """
    p1 = np.array(p1)
    p2 = np.array(p2)

    min_rc = np.minimum(p1, p2) - padding
    max_rc = np.maximum(p1, p2) + 1 + padding

    # Enforce minimum aspect ratio if requested
    if min_ratio:

            
        height = max_rc[0] - min_rc[0]
        width  = max_rc[1] - min_rc[1]

        if height == 0: height = 1
        if width == 0:  width = 1

        current_ratio = min(width / height, height / width)

        if current_ratio < min_ratio:
            # Enlarge the shorter side
            center = (min_rc + max_rc) // 2

            if width < height:
                desired_width = int(np.ceil(height * min_ratio))
                half_w = desired_width // 2
                min_rc[1] = center[1] - half_w
                max_rc[1] = center[1] + half_w + (desired_width % 2)
            else:
                desired_height = int(np.ceil(width * min_ratio))
                half_h = desired_height // 2
                min_rc[0] = center[0] - half_h
                max_rc[0] = center[0] + half_h + (desired_height % 2)

    # Clip to array bounds
    min_rc = np.clip(min_rc, [0, 0], shape)
    max_rc = np.clip(max_rc, [0, 0], shape)

    return slice(min_rc[1], max_rc[1]), slice(min_rc[0], max_rc[0])

def pix_line_length (pixels):
    
    # Find indices where matrix == search_value
    # y_idx, x_idx = np.where(matrix == search_value)

    # Combine into list of [x, y] pixel coordinates (in order of appearance)
    # pixels = np.stack((x_idx, y_idx), axis=1)
 
    # Calculate the differences between successive pixels
    deltas = np.diff(pixels, axis=0)
    
    if np.any (deltas > 1) : raise Exception ("Broken pixel line !")
                                              
    #Convert to movement lengths:
        # - Straight (x or y offset = 1, the other = 0) → distance = 1
        # - Diagonal (x and y offsets = ±1) → distance = √2
    lengths = np.where(
        np.abs(deltas).sum(axis=1) == 2,  # both x and y changed (diagonal)
        np.sqrt(2), 1 )
    
    return lengths.sum()

@njit
def polygons_to_rings(nparray):
    mask = nparray
    h, w = mask.shape

    # store segments in fixed arrays (worst case bound)
    max_segs = (h - 1) * (w - 1) * 2

    x1 = np.empty(max_segs, dtype=np.float64)
    y1 = np.empty(max_segs, dtype=np.float64)
    x2 = np.empty(max_segs, dtype=np.float64)
    y2 = np.empty(max_segs, dtype=np.float64)

    n = 0

    # -------------------------
    # 1. marching squares
    # -------------------------
    for i in range(h - 1):
        for j in range(w - 1):

            a = mask[i, j]
            b = mask[i, j+1]
            c = mask[i+1, j]
            d = mask[i+1, j+1]

            case = a | (b << 1) | (c << 2) | (d << 3)

            if case == 1 or case == 14:
                x1[n], y1[n] = j, i + 0.5
                x2[n], y2[n] = j + 0.5, i
                n += 1

            elif case == 2 or case == 13:
                x1[n], y1[n] = j + 0.5, i
                x2[n], y2[n] = j + 1, i + 0.5
                n += 1

            elif case == 4 or case == 11:
                x1[n], y1[n] = j, i + 0.5
                x2[n], y2[n] = j + 0.5, i + 1
                n += 1

            elif case == 8 or case == 7:
                x1[n], y1[n] = j + 0.5, i + 1
                x2[n], y2[n] = j + 1, i + 0.5
                n += 1

    # -------------------------
    # 2. naive ring building (deterministic walk)
    # -------------------------

    
    max_segs = 2 * h * w
    max_points = 4 * h * w
    max_rings = max_segs // 3

    rings = np.zeros((max_rings, max_points, 2), dtype=np.float64)
    ring_len = np.zeros(max_rings, dtype=np.int32)

    used = np.zeros(n, dtype=np.uint8)

    r = 0

    for e in range(n):
        if used[e]:
            continue

        # start new ring
        sx, sy = x1[e], y1[e]
        cx, cy = x2[e], y2[e]

        rings[r, 0, 0] = sx
        rings[r, 0, 1] = sy
        length = 1

        used[e] = 1

        while True:
            found = False

            for k in range(n):
                if used[k]:
                    continue

                if x1[k] == cx and y1[k] == cy:
                    rings[r, length, 0] = cx
                    rings[r, length, 1] = cy
                    length += 1

                    cx, cy = x2[k], y2[k]
                    used[k] = 1
                    found = True
                    break

            if not found:
                break

            if cx == sx and cy == sy:
                break

        ring_len[r] = length
        r += 1

        if r == max_rings:
            break

    return rings, ring_len, r


def build_features(rings, ring_len, rcount):
    feats = []
    
    # start with the largest one
    idx = np.argsort(ring_len[:rcount])[::-1]
    
    for r in idx:
        pts = []

        for i in range(ring_len[r]):
            x = rings[r, i, 0]
            y = rings[r, i, 1]
            pts.append(QgsPointXY(x, y))

        if len(pts) < 3:
            continue 

        if pts[0] != pts[-1]:
            pts.append(pts[0])

        f = QgsFeature()
        f.setGeometry(QgsGeometry.fromPolygonXY([pts]))
        feats.append(f)

    return feats


def create_output_layer(path, crs, field_list, feature_type=QgsWkbTypes.Polygon):

    fields = QgsFields()
    fields.append(QgsField("id", QVariant.Int))
    for name, ftype in field_list:
        fields.append(QgsField(name, ftype))

    writer = QgsVectorFileWriter(
        path,
        "UTF-8",
        fields,
        feature_type,
        QgsCoordinateReferenceSystem(crs),
        "GPKG"
    )

    return writer


def quantize_costs(costs, scale=100000, nodata=-1):
    """
    Quantize raster costs into fixed-point int64 values.

    Parameters
    ----------
    costs : np.ndarray
        2D floating-point cost raster.
    scale : int
        Quantisation factor (default: 100000).
    nodata : int or float
        NoData value in the input raster.

    Returns
    -------
    np.ndarray
        Quantised int64 raster, with -1 for NoData.
    """
    if not isinstance(scale, (int, np.integer)) or scale <= 0:
        raise ValueError("scale must be a positive integer")

    costs = np.asarray(costs)

    valid = np.isfinite(costs) & (costs != nodata)

    if np.any(valid & (costs < 0)):
        raise ValueError("Valid raster costs must be nonnegative")

    result = np.full(costs.shape, -1, dtype=np.int64)

    if np.any(valid):
        values = costs[valid].astype(np.float64)
