"""Flask blueprint for the CaeNDR QTG map.

    from qtg_map import qtg_map_bp
    app.register_blueprint(qtg_map_bp, url_prefix="/tools/qtg-map")

Routes: the page (/), the widget alone for an iframe (/embed), and the data (/data.json).
"""
import json
from pathlib import Path

from flask import Blueprint, current_app, jsonify, render_template

DATA_FILE = Path(__file__).with_name("qtg.json")

qtg_map_bp = Blueprint(
    "qtg_map", __name__,
    template_folder="templates", static_folder="static", static_url_path="/static",
)


def load_data():
    return json.loads(DATA_FILE.read_text(encoding="utf-8"))


@qtg_map_bp.route("/")
def qtg_map():
    # In CaeNDR set QTG_MAP_LAYOUT = "_layouts/default.html" to get the site's header and footer.
    layout = current_app.config.get("QTG_MAP_LAYOUT", "qtg_map/standalone.html")
    return render_template(
        "qtg_map/page.html",
        qtg_layout=layout,
        qtg_data=load_data(),
        title="From QTL to Gene",
        tool_alt_parent_breadcrumb={"title": "Tools", "url": "/tools"},
    )


@qtg_map_bp.route("/embed")
def embed():
    return render_template("qtg_map/page.html", qtg_layout="qtg_map/standalone.html",
                           qtg_data=load_data(), title="From QTL to Gene", embed=True)


@qtg_map_bp.route("/data.json")
def data():
    return jsonify(load_data())
