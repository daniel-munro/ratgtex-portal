"""Build a temporary portal and serve it alongside the API on loopback."""
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

from flask import Flask, redirect, request, send_from_directory
from werkzeug.serving import run_simple
from werkzeug.utils import safe_join

from api.app import api
from api.predictions import download_dir


def send_download(directory, name):
    # Gzip is part of the file, not an HTTP encoding for the browser to undo.
    if name.endswith(".gz"):
        return send_from_directory(directory, name, mimetype="application/gzip", as_attachment=True)
    return send_from_directory(directory, name)


def preview_app(site):
    static = Flask(__name__, static_folder=None)
    release = Path(api.config["DATA_DIR"]).resolve()
    predictions = download_dir(release)

    @static.get("/data/v5/site/autocomplete.json")
    def autocomplete():
        return send_from_directory(release / "site", "autocomplete.json")

    @static.get("/data/v5/downloads/<path:name>")
    def download(name):
        return send_download(release / "downloads", name)

    @static.get("/data/predict/<path:name>")
    def prediction_download(name):
        return send_download(predictions, name)

    @static.get("/data/<any(v1,v2,v3,v4,studies):archive>/<path:name>")
    def archived(archive, name):
        return send_download(Path.cwd() / "data" / archive, name)

    @static.get("/", defaults={"name": ""})
    @static.get("/<path:name>")
    def page(name):
        target = safe_join(site, name)
        if target and Path(target).is_dir():
            if not request.path.endswith("/"):
                url = urlsplit(request.url)
                return redirect(url._replace(path=url.path + "/").geturl())
            name += "index.html"
        return send_from_directory(site, name)

    # Dispatch before Flask so the API's JSON cache never handles static files.
    def dispatch(environ, start_response):
        app = api if environ["PATH_INFO"].startswith("/api/v5/") else static
        return app(environ, start_response)

    return dispatch


if __name__ == "__main__":
    with TemporaryDirectory() as site:
        subprocess.run(["npm", "run", "build"], check=True)
        subprocess.run(["bundle", "exec", "jekyll", "build", "--destination", site], check=True)
        run_simple("127.0.0.1", int(os.environ.get("SITE_PORT", 4001)),
                   preview_app(site), threaded=True)
