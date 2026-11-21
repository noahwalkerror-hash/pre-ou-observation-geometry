export default function renderFrame({ parentElement, data }) {
  const svg = parentElement.querySelector("svg");
  const part = name => svg.querySelector(`[data-frame="${name}"]`);
  const axes = part("axes");
  const qLabel = part("q-label");
  const hLabel = part("h-label");
  const arc = part("arc");
  const angleLabel = part("angle-label");

  function position(label, x, y) {
    label.setAttribute("x", x);
    label.setAttribute("y", y);
  }

  function draw(degrees) {
    const radians = degrees * Math.PI / 180;
    const c = Math.cos(radians);
    const s = Math.sin(radians);
    // Positive physical angles are counterclockwise; SVG's y axis points down.
    axes.setAttribute("transform", `rotate(${-degrees})`);
    position(qLabel, 119 * c + 5, -119 * s - 3);
    position(hLabel, -119 * s - 5, -119 * c - 3);
    arc.setAttribute("d", degrees ? `M23 0 A23 23 0 0 0 ${23 * c} ${-23 * s}` : "");
    position(angleLabel, 33 * Math.cos(radians / 2), -33 * Math.sin(radians / 2) - 1);
    angleLabel.setAttribute("visibility", degrees < 12 ? "hidden" : "visible");
    svg.dataset.angle = String(degrees);
  }

  // The server sends the full-precision angle on mount and on every preset.
  draw(data.angle);
  const control = document.querySelector(".st-key-angle_control");
  if (!control) return;
  function followThumb() {
    const thumb = control.querySelector('input[type="range"], [role="slider"]');
    if (!thumb) return;
    const degrees = Number.parseFloat(thumb.getAttribute("aria-valuetext")
      || thumb.getAttribute("aria-valuenow") || thumb.value);
    if (Number.isFinite(degrees) && degrees >= 0 && degrees <= 90) {
      draw(Math.abs(degrees - data.angle) < 0.0000005 ? data.angle : degrees);
    }
  }

  // Streamlit commits the widget on release. Follow its accessible value
  // during the drag, including versions that implement a custom ARIA slider.
  const observer = new MutationObserver(followThumb);
  observer.observe(control, {
    subtree: true, attributes: true, attributeFilter: ["aria-valuetext", "aria-valuenow", "value"],
  });
  control.addEventListener("input", followThumb);
  return () => {
    observer.disconnect();
    control.removeEventListener("input", followThumb);
  };
}
