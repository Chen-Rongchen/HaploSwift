"""Verify the frozen r70 figure content and rendered geometry in CI."""

from hashlib import sha256
from pathlib import Path
from struct import unpack_from
from subprocess import check_output
from xml.etree import ElementTree as ET

# Labels in drawing order distinguish the published figures from provisional output.
FIGURES = {
    "Fig1": (243.0, "abcd", "ba96524cfa33855199339de5c2a6ef6875321131ea3a25e3f8867cda655f09c0"),
    "Fig2": (138.5, "abc", "1f017e898287912dc7cde3ca6d25acd4603c544250aa1e92462d907f86bc8984"),
    "Fig3": (197.0, "abcd", "0d656d8346321cc20e55c71ae390f3ad59526bbb9508e2e4b91e1c7dc59ac92b"),
    "Fig4": (187.0, "abcd", "15248ada470ddac2eb1259217f96c8f44cae8603e5f4aa4d1141445d272556bd"),
    "FigS1": (140.0, "abc", "16489b6239ad4e78b33fe33c2bc518b5fdb73a8e0237ff779311189699448636"),
    "FigS2": (183.452, "ab", "13d9aeee28114f638345a538dae0956df46369d08c2dba3a60215e75c228309a"),
    "FigS3": (147.5, "abc", "bf79f5ecf2a6102af59f015ade7df2818ae69ba856214d15d256b0ee3d549d17"),
    "FigS4": (131.4, "abc", "5d4a15e332f8729a932dcd7c44ab2a7227f98508551839c28bb07f932a44177a"),
}


def verify_png(path):
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n", path
    assert unpack_from(">I", data, 16)[0] == 4250, path
    offset = 8
    while offset < len(data):
        length = unpack_from(">I", data, offset)[0]
        if data[offset + 4:offset + 8] == b"pHYs":
            assert unpack_from(">IIB", data, offset + 8) == (23622, 23622, 1), path
            return
        offset += length + 12
    raise AssertionError(f"{path} is missing its 600 dpi density")


def verify_figure(root, name, height, letters, expected_labels):
    svg = ET.parse(root / f"{name}.svg").getroot()
    assert svg.attrib["width"] == "180mm" and float(svg.attrib["height"][:-2]) == height, name
    texts = svg.findall(".//{*}text")
    labels = [text.text or "" for text in texts]
    assert sha256("\0".join(labels).encode()).hexdigest() == expected_labels, name
    tags = {
        text.text: text for text in texts
        if text.get("id") == "panel-letter" or
        "font-size: 14.00px; font-weight: bold;" in text.get("style", "")
    }
    assert set(tags) == set(letters), name
    assert abs(float(tags["a"].attrib["x"]) - 9.64) < 0.25, name
    for text in tags.values():
        style = text.get("style", "")
        assert ((text.get("font-family"), text.get("font-weight"), text.get("font-size")) ==
                ("Arial", "bold", "14") or 'font-family: "Arial"' in style), name

    pdf = ET.fromstring(check_output(["pdftotext", "-bbox", str(root / f"{name}.pdf"), "-"]))
    page, = pdf.findall(".//{*}page")
    assert abs(float(page.attrib["width"]) - 180 * 72 / 25.4) < 1, name
    assert abs(float(page.attrib["height"]) - height * 72 / 25.4) < 1, name
    words = page.findall(".//{*}word")
    assert words, name
    for word in words:
        x0, y0, x1, y1 = (float(word.attrib[key]) for key in ("xMin", "yMin", "xMax", "yMax"))
        assert -0.2 <= x0 <= x1 <= float(page.attrib["width"]) + 0.2, (name, word.text)
        assert -0.2 <= y0 <= y1 <= float(page.attrib["height"]) + 0.2, (name, word.text)
    verify_png(root / f"{name}.png")
    print(f"{name}: labels, panel letters, trim bounds and 600 dpi verified")


if __name__ == "__main__":
    directory = Path(__file__).resolve().parent
    for figure, reference in FIGURES.items():
        verify_figure(directory, figure, *reference)
