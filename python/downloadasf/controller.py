"""Sentinel-1 search backend called by the Preprocessing app.

Usage: python controller.py search|login

Requests and results are JSON files exchanged with MATLAB in the folder
given by PHASE_ASF_DATA_DIR (see functionality.read_json).
"""
import API
import sys
import functionality


def run_login():
    """Check login_request.json credentials and write login_result.json."""
    userInfo = functionality.read_json("login_request.json")

    username = userInfo.get("username")
    password = userInfo.get("password")

    login_result = {}

    if API.check_login(username, password):
        login_result["status"] = "success"
        print("login ok")
    else:
        login_result["status"] = "failure"
        print("login faild, password or username wrong")

    functionality.write_json("login_result.json", login_result)


def run_search():
    """Search ASF for search_request.json; write search_summary.json and download_data.json."""
    request_data = functionality.read_json("search_request.json")
    params = functionality.build_search_parameters(request_data)
    response = API.search_asf(params)

    if response is None:
        print("request faild")
        return

    data = response.json()
    print("Number of raw ASF features:", len(data["features"]))

    # Optional temporal thinning requested by the user
    sampling = request_data.get("sampling")
    if sampling:
        data["features"] = functionality.sampling_rate(
            data["features"],
            sampling.get("rate"),
            sampling.get("unit")
        )

    info = functionality.relevant_info(data)

    # The footprint that best contains the AOI centre suggests path, frame and direction
    aoi_lon, aoi_lat = functionality.find_aoi_center(request_data["aoi"])
    best_product = functionality.best_footprint(info["information"], aoi_lon, aoi_lat)

    download_info = {
        "information": [
            {
                "sceneName": product["sceneName"],
                "url": product["url"]
            }
            for product in info["information"]
        ]
    }

    functionality.write_json("download_data.json", download_info)

    # Summary for MATLAB: size, footprint, path and frame of each product
    products = []

    for product in info["information"]:
        products.append({
            "sceneName": product["sceneName"],
            "size": round(product["size"], 2),
            "size_bytes": product["size_bytes"],
            "startTime": product["startTime"],
            "pathNumber": product["pathNumber"],
            "frameNumber": product["frameNumber"],
            "flightDirection": product["flightDirection"],
            "footprint": product["footprint"]
        })

    summary = {
        "product_count": info["product_count"],
        "total_size_gb": round(info["total_size_gb"], 2),
        "total_size_bytes": info["total_size_bytes"],
        "products": products
    }

    if best_product:
        summary.update({
            "best_path": best_product["pathNumber"],
            "best_frame": best_product["frameNumber"],
            "best_direction": best_product["flightDirection"]
        })
    else:
        summary.update({
            "best_path": None,
            "best_frame": None,
            "best_direction": None,
            "warning" : "no products footptint contains the AOI center"
        })


    functionality.write_json("search_summary.json", summary)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Missing mode. Use: search or login.")
        sys.exit(1)

    mode = sys.argv[1]


    if mode == "search":
        run_search()

    elif mode == "login":
        run_login()

    else:
        print(f"unknown mode{mode}")
        sys.exit(1)
