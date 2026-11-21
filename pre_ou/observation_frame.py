"""Mount the observation-frame diagram beside the native angle slider."""
from pathlib import Path

from streamlit.components.v2 import component


observation_frame = component(
    "observation_frame",
    html=Path(__file__).with_suffix(".svg").read_text(encoding="utf-8"),
    js=Path(__file__).with_suffix(".js").read_text(encoding="utf-8"),
)
