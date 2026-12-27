import re
from paraview.simple import *

# Option A: Read directly from an OpenFOAM probes dictionary file
PROBES_FILE = "system/probes"  # e.g., "system/probes" or "0/probes" — leave None to use embedded points

# Option B: Embedded probeLocations from your dictionary
EMBEDDED_PROBES = """
"""

SPHERE_RADIUS = 0.0005  # Adjust based on your mesh scale (meters)
THETA_RES = 24
PHI_RES = 24


def parse_probe_locations(text: str):
    match = re.search(r"probeLocations\s*\((.*?)\)\s*;", text, flags=re.DOTALL)
    if not match:
        raise ValueError("Could not find a 'probeLocations (...);' block.")
    block = match.group(1)
    coords = []
    for x, y, z in re.findall(
        r"\(\s*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)\s+"
        r"([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)\s+"
        r"([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)\s*\)",
        block,
    ):
        coords.append((float(x), float(y), float(z)))
    if not coords:
        raise ValueError("No valid (x y z) tuples found inside probeLocations.")
    return coords


def main():
    if PROBES_FILE:
        with open(PROBES_FILE, "r", encoding="utf-8") as f:
            raw_text = f.read()
    else:
        raw_text = EMBEDDED_PROBES

    points = parse_probe_locations(raw_text)
    print(f"Loaded {len(points)} probe locations.")

    render_view = GetActiveViewOrCreate("RenderView")
    sphere_sources = []

    for idx, (x, y, z) in enumerate(points):
        s = Sphere(registrationName=f"ProbeSphere_{idx}")
        s.Center = [x, y, z]
        s.Radius = SPHERE_RADIUS
        s.ThetaResolution = THETA_RES
        s.PhiResolution = PHI_RES
        sphere_sources.append(s)

    # Group into a single pipeline object for clean visibility & styling control
    grouped = GroupDatasets(registrationName="ProbeSpheres_All", Input=sphere_sources)
    display = Show(grouped, render_view)
    display.Representation = "Surface"
    display.DiffuseColor = [1.0, 0.2, 0.1]  # Bright red-orange for contrast against grid
    display.Opacity = 0.9

    render_view.ResetCamera()
    Render()


#if __name__ == "__main__":
main()
