"""Earthdata login check and ASF catalogue search for the Sentinel-1 downloader."""
import requests
import asf_search as asf


def check_login(username, password):
    """Return True when the Earthdata credentials open the user's profile."""
    try:
        session = asf.ASFSession().auth_with_creds(username, password)
        response = session.get(
            "https://urs.earthdata.nasa.gov/profile",
            timeout=30
        )

        if response.status_code == 200:
            return True

        print("Login failed with status:", response.status_code)
        return False

    except Exception as e:
        print("Login failed:", e)
        return False


def search_asf(params):
    """Query the ASF search API; return the response, or None on network errors."""
    base_URL = "https://api.daac.asf.alaska.edu/services/search/param"

    try:
        return requests.get(base_URL, params=params, timeout=30)
    except requests.exceptions.RequestException as e:
        print("Request failed:", e)
        return None
