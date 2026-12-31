"""A file of the contract written and read by nothing but OML_CONTRACT.md."""

import json
import math
import re
import struct
from pathlib import Path

import numpy as np
import pytest
import setuav_kernel as kernel
import shapes

CONTRACT = Path(__file__).parents[2] / "OML_CONTRACT.md"
HERE = np.eye(4).ravel().tolist()


def packed(text, numbers):
    body = json.dumps(text).encode()
    body += b" " * (-len(body) % 8)
    return b"SOML" + struct.pack("<IQ", 2, len(body)) + body + np.asarray(numbers, "<f8").tobytes()


def unpacked(file):
    assert file[:4] == b"SOML"
    version, length = struct.unpack_from("<IQ", file, 4)
    assert version == 2
    assert length % 8 == 0
    text = json.loads(file[16 : 16 + length])
    numbers = np.frombuffer(file, "<f8", offset=16 + length)
    blocks = [
        numbers[b["offset"] // 8 : b["offset"] // 8 + b["count"]] for b in text.pop("buffers")
    ]
    return text, blocks


@pytest.fixture
def boom():
    """A straight tube with a square section of four patches, one of them rational."""
    corners = np.array([[0, 10, 10], [0, -10, 10], [0, -10, -10], [0, 10, -10], [0, 10, 10]])
    blocks = [[0, 0, 1, 1], [0, 0, 600, 600]]
    patches, edges = [], []
    for side in range(4):
        near = corners[side : side + 2]
        blocks.append(np.concatenate([near, near + [600, 0, 0]]).ravel().tolist())
        patches.append(
            {
                "id": f"boom/{side}",
                "degree": [1, 1],
                "size": [2, 2],
                "knots_u": 0,
                "knots_v": 1,
                "points": len(blocks) - 1,
            }
        )
        edges.append({"between": [f"boom/{side}:u1", f"boom/{(side + 1) % 4}:u0"], "sharp": True})
    blocks.append([1, 2, 1, 2])
    patches[0]["weights"] = patches[2]["weights"] = len(blocks) - 1
    for patch in (patches[1], patches[3]):
        patch["weights"] = len(blocks)
    blocks.append([2, 1, 2, 1])
    buffers, numbers = [], []
    for block in blocks:
        buffers.append({"offset": 8 * len(numbers), "count": len(block)})
        numbers += block
    text = {
        "contract": 2,
        "kernel": "0.1.0",
        "tolerance": 0.01,
        "parts": [
            {
                "id": "boom",
                "component": "boom-1",
                "kind": "boom",
                "matrix": HERE,
                "patches": patches,
                "edges": edges,
                "ends": {"v0": "flat", "v1": "open"},
                "skeleton": {
                    "stations": [
                        {
                            "patch": "boom/0",
                            "v": 600,
                            "position": [600, 0, 0],
                            "profile": {"shape": "square", "width": 20},
                        }
                    ]
                },
            },
            {"id": "copy", "component": "boom-1", "mirror_of": "boom", "matrix": HERE},
        ],
        "joints": [{"kind": "enters", "part": "copy", "host": "boom"}],
        "buffers": buffers,
    }
    return text, numbers


def test_the_kernel_reads_what_the_document_describes(boom):
    text, numbers = boom
    document = kernel.read(packed(text, numbers))
    part = document.parts[0]
    assert (part.id, part.component, part.kind) == ("boom", "boom-1", "boom")
    assert part.ends == [kernel.End.FLAT, kernel.End.OPEN]
    assert [patch.id for patch in part.patches] == [f"boom/{side}" for side in range(4)]
    top = part.patches[0].surface
    assert top.at(0, 600).place == (600, 10, 10)
    assert math.dist(top.normal(0.5, 300), (0, 0, 1)) <= shapes.normal_off(top, 0.5, 300)
    station = part.skeleton.stations[0]
    assert station.position == (600, 0, 0)
    assert station.chord is None
    assert station.profile.sizes == [("width", 20)]
    assert document.mirrored[0].mirror_of == "boom"
    assert isinstance(document.joints[0], kernel.Enters)


def test_what_the_kernel_writes_is_what_the_document_describes(boom):
    text, numbers = boom
    written, blocks = unpacked(kernel.write(kernel.read(packed(text, numbers))))
    old = [np.array(numbers[b["offset"] // 8 :][: b["count"]]) for b in text.pop("buffers")]
    for before, after in zip(*(t["parts"][0]["patches"] for t in (text, written)), strict=True):
        for name in ("knots_u", "knots_v", "points", "weights"):
            assert np.array_equal(old[before.pop(name)], blocks[after.pop(name)])
    assert written == text


def test_the_example_of_the_document_is_valid():
    text = json.loads(re.search(r"```json\n(.*?)```", CONTRACT.read_text("utf-8"), re.S)[1])
    random = np.random.default_rng(0)
    blocks = [random.uniform(-90, 90, block["count"]) for block in text["buffers"]]

    def fill_knots(block, degree):
        inner = np.linspace(0, 1, len(blocks[block]) - 2 * degree)
        blocks[block] = np.pad(inner, degree, mode="edge")

    for part in text["parts"]:
        for patch in part["patches"]:
            fill_knots(patch["knots_u"], patch["degree"][0])
            fill_knots(patch["knots_v"], patch["degree"][1])
            rows = blocks[patch["points"]].reshape(patch["size"][1], patch["size"][0], 3)
            rows[:, -1] = rows[:, 0]  # Closed around the section.
    curve = text["joints"][0]["trace"][0]["curve"]
    fill_knots(curve["knots"], curve["degree"])
    document = kernel.read(packed(text, np.concatenate(blocks)))
    assert [part.kind for part in document.parts] == ["fuselage", "root"]
    assert document.joints[0].trace[0].curve.basis.degree == 3


def test_a_broken_file_says_what_is_wrong(boom):
    text, numbers = boom
    text["parts"][0]["edges"][0]["between"][1] = "boom/2:u0"
    with pytest.raises(ValueError, match="not the same edge"):
        kernel.read(packed(text, numbers))
    with pytest.raises(ValueError):
        kernel.read(b"")
