"""Helpers of the ASF search backend: JSON exchange, search parameters, results."""
import json
import os
from datetime import datetime
from collections import defaultdict
from shapely.geometry import Point, Polygon


def read_json(filename):
    """Read FILENAME from PHASE_ASF_DATA_DIR (default: this folder)."""
    path = os.path.join(os.environ.get("PHASE_ASF_DATA_DIR", os.path.dirname(__file__)), filename)

    with open(path, "r") as f:
        return json.load(f)


def write_json(filename, data):
    """Write DATA as JSON to FILENAME in PHASE_ASF_DATA_DIR (default: this folder)."""
    path = os.path.join(os.environ.get("PHASE_ASF_DATA_DIR", os.path.dirname(__file__)), filename)

    with open(path, "w") as f:
        json.dump(data, f, indent=4)


def build_aoi(aoi):
    """WKT geometry (POINT, LINESTRING or POLYGON) of the AOI request."""
    aoi_type = aoi["type"]

    if aoi_type == "point":
        lon, lat = aoi["coordinates"]
        return f"POINT({lon} {lat})"

    elif aoi_type == "line":
        coords = aoi["coordinates"]
        line_coords = ", ".join(f"{lon} {lat}" for lon, lat in coords)
        return f"LINESTRING({line_coords})"

    elif aoi_type in ["polygon", "rectangle"]:
        coords = aoi.get("coordinates", aoi.get("corners"))
        polygon_coords = coords + [coords[0]]
        poly_string = ", ".join(f"{lon} {lat}" for lon, lat in polygon_coords)
        return f"POLYGON(({poly_string}))"

    else:
        raise ValueError(f"Unsupported AOI type: {aoi_type}")


def handle_multi_variable(params, asf_name, value):
    """Set PARAMS[ASF_NAME] when VALUE is given (multi-valued filters)."""
    if value:
        params[asf_name] = value


def build_search_parameters(data):
    """ASF search parameters for a Sentinel-1 request read from MATLAB."""
    aoi = data["aoi"]
    start_date = data.get("startDate")
    end_date = data.get("endDate")
    pathStart = data.get("pathStart")
    pathEnd = data.get("pathEnd")
    frameStart = data.get("frameStart")
    frameEnd = data.get("frameEnd")

    params = {
        "dataset": "SENTINEL-1",
        "intersectsWith": build_aoi(aoi),
        "output": "geojson"
    }

    if start_date:
        params["start"] = start_date
    if end_date:
        params["end"] = end_date + "T23:59:59Z"
    handle_multi_variable(params, "polarization", data.get("polarization"))
    handle_multi_variable(params, "processingLevel", data.get("processingLevel"))
    handle_multi_variable(params, "beamMode", data.get("beamMode"))
    handle_multi_variable(params, "flightDirection", data.get("flightDirection"))
    handle_multi_variable(params, "platform", data.get("subtype"))
    handle_multi_variable(params, "groupID", data.get("groupID"))

    if pathStart and pathEnd:
        params["relativeOrbit"] = f"{pathStart}-{pathEnd}"
    elif pathStart:
        params["relativeOrbit"] = pathStart
    elif pathEnd:
        params["relativeOrbit"] = pathEnd

    if frameStart and frameEnd:
        params["frame"] = f"{frameStart}-{frameEnd}"
    elif frameStart:
        params["frame"] = frameStart
    elif frameEnd:
        params["frame"] = frameEnd
    return params


def relevant_info(data):
    """Products (.zip only) with the fields shown to the user, plus total size."""
    features = data["features"]
    results = []
    total_size = 0
    product_count = 0

    for feature in features:
        props = feature["properties"]

        url = props.get("url", "")
        if not url.endswith(".zip"):
            continue

        size_bytes = props.get("bytes", 0)
        total_size += size_bytes
        startTime = props.get("startTime", "")
        date = startTime[:10]

        results.append({
        "sceneName": props["sceneName"],
        "url": url,
        "size": size_bytes / (1024**3),
        "size_bytes": size_bytes,
        "startTime": date,
        "pathNumber": props["pathNumber"],
        "frameNumber": props["frameNumber"],
        "footprint": feature["geometry"],
        "flightDirection": props["flightDirection"]
    })

    total_size_gb = total_size / (1024**3)
    product_count = len(results)
    return {
        "information": results,
        "total_size_gb": total_size_gb,
        "total_size_bytes": total_size,
        "product_count" : product_count
    }


def sampling_rate(information, rate, period):
    """Keep at most RATE products per week/month/year, evenly spaced in time."""
    if not rate or rate <= 0 or not period:
        return information

    period = str(period).lower()

    # Group by week, month or year
    groups = defaultdict(list)
    for product in information:
        props = product["properties"]

        url = props.get("url", "")
        if not url.endswith(".zip"):
            continue

        date = datetime.fromisoformat(
            props["startTime"].replace("Z", "+00:00")
        )

        if period == "week":
            year, week, _ = date.isocalendar()
            key = f"{year}-W{week}"
        elif period == "month":
            key = date.strftime("%Y-%m")
        elif period == "year":
            key = date.strftime("%Y")
        else:
            raise ValueError(f"Unsuported sampling period: {period}")

        groups[key].append(product)

    sampled = []
    for key in sorted(groups.keys()):
        products = sorted(
            groups[key],
            key=lambda product: product["properties"]["startTime"]
        )

        # Fewer products than requested: keep them all
        if len(products) <= rate:
            sampled.extend(products)
            continue

        step = len(products) / rate

        for i in range(rate):
            index = int(i * step)
            sampled.append(products[index])
    return sampled


def best_footprint(products, aoi_lon, aoi_lat):
    """Product whose footprint contains the AOI centre most deeply, or None."""
    aoi_center = Point(aoi_lon, aoi_lat)

    best_product = None
    best_score = -1

    for product in products:
        coords = product["footprint"]["coordinates"][0]
        polygon = Polygon(coords)

        if not polygon.contains(aoi_center):
            continue

        # Prefer the footprint whose boundary is farthest from the AOI centre
        score = aoi_center.distance(polygon.boundary)

        if score > best_score:
            best_score = score
            best_product = product

    return best_product


def find_aoi_center(aoi):
    """Longitude and latitude of the AOI centre (centroid for lines and polygons)."""
    if aoi["type"] == "point":
        lon, lat = aoi["coordinates"]
        return lon, lat

    elif aoi["type"] == "line":
        coords = aoi["coordinates"]

    elif aoi["type"] in ["polygon", "rectangle"]:
        coords = aoi.get("coordinates", aoi.get("corners"))

    polygon = Polygon(coords)
    center = polygon.centroid

    return center.x, center.y
