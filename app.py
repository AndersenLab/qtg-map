"""Run the map on its own: python app.py, then open http://127.0.0.1:5000
Write one self-contained HTML file: python app.py --build dist/index.html
"""
import sys
from pathlib import Path

from flask import Flask, redirect, render_template, url_for

from qtg_map import load_data, qtg_map_bp

app = Flask(__name__)
app.register_blueprint(qtg_map_bp, url_prefix="/tools/qtg-map")


@app.route("/")
def home():
    return redirect(url_for("qtg_map.qtg_map"))


def build(path):
    static = Path(__file__).parent / "qtg_map/static"
    inline = {"css": (static / "qtg-map.css").read_text(encoding="utf-8"),
              "js": (static / "qtg-map.js").read_text(encoding="utf-8")}
    with app.test_request_context():
        html = render_template("qtg_map/page.html", qtg_layout="qtg_map/standalone.html",
                               qtg_data=load_data(), qtg_inline=inline, title="From QTL to Gene")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(html, encoding="utf-8")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--build"]:
        build(sys.argv[2])
    else:
        app.run(debug=True)
