# OML contract, version 2 (draft)

The contract hands the outer surface (Outer Mold Line, OML) of an airframe to any program that works on it. It carries the finished surface, never the parameters it was made from, so a reader does not calculate a shape.

Every kind of part is described by the same three things: **patches** (its surface), a **skeleton** (its sections and lines) and **joints** (what it meets, and how).

## 1. Container

One file, little-endian:

| Bytes | Content |
|---|---|
| 0–3 | `SOML` |
| 4–7 | `uint32`, the contract version |
| 8–15 | `uint64`, the length of the JSON in bytes, padding included |
| 16– | JSON in UTF-8, padded with spaces to a multiple of 8 |
| then | the numbers, `float64` |

`buffers` lists the blocks of numbers: `offset` in bytes from the first number, `count` in numbers. Elsewhere in the JSON a block is named by its place in that list. Within one process the same JSON and numbers are passed without the container.

## 2. Conventions

- Lengths are in mm, angles in degrees. X points aft, Y to starboard, Z up.
- `matrix` is 4×4, row by row, and takes a part from its own frame to that of the airframe.
- The version is one whole number. Any change of meaning and any new field raises it. A reader refuses a version or a field it does not know.
- A reader also refuses numbers that are not finite, knots that fall, counts that do not match, ids that are not unique and references that lead nowhere.

## 3. Parts

| Field | Meaning |
|---|---|
| `id` | Unique. It stays the same while the shape is edited. |
| `component` | The id of the project's component that the part draws. |
| `kind` | `fuselage`, `pod`, `boom`, `lifting_surface`, `tip`, `root` or `rounding` |
| `matrix` | Where the part stands. Moving a part changes only this. |
| `patches`, `edges`, `ends`, `skeleton` | See below. |

A mirrored copy holds `id`, `component`, `mirror_of` and `matrix` only. Its matrix holds the reflection, so its normals have to be turned around.

## 4. Patches

A patch is a whole NURBS surface, never trimmed: `degree` and `size` as `[u, v]`, and the blocks `knots_u`, `knots_v`, `points` and, for a rational one, `weights`.

- `u` runs around the section, `v` along the length or the span.
- A degree is from 1 to 5. No shape needs more: 5 is that of a root tangent to its body, which has to follow the direction and the bend of the surface at both of its ends.
- Knots are clamped and given in full: `size + degree + 1` of them.
- `points` are x, y, z in the part's own frame; `u` runs fastest.
- The normal `du × dv` points out of the part.
- There are no periodic patches. One that closes around the section shares its `u0` and `u1` edges with itself. That seam is at the bottom in the middle of a body, and at the trailing edge of a lifting surface.
- A patch is at least C1 inside, and its knots say so: an inner one comes at most `degree - 1` times. **Every sharp line is the edge of a patch.**
- A trailing edge with a thickness is a patch of its own.
- Patches of a part that lie side by side share their `v`.

A curve is written as `degree`, `knots`, `points` and, for a rational one, `weights`, in the same way.

## 5. Edges and ends

The edges of a patch are named `<patch>:u0`, `u1`, `v0` and `v1`; `<part>:v0` is where a whole part starts and `<part>:v1` where it ends. `<part>:u0` and `<part>:u1` run along all patches of a part that lie one behind the other.

`edges` lists the pairs of a part's edges that are one, and whether they are `sharp`.

`ends` says how a part ends at `v0` and `v1`:

- `flat`: closed by a plane. The plane is not sent; its outline is the edge.
- `point`: the surface runs into a point.
- `joined`: a joint says what is there.
- `open`: nothing closes it.

## 6. Joints

| `kind` | Meaning | Examples |
|---|---|---|
| `shares_edge` | Two parts have the same edge. Nothing has to be cut. | winglet and wing, root and wing, blended body and wing, both halves of a wing |
| `lands_on` | An edge of `part` lies on the surface of `host`, which is open inside of it. | a root tangent to its body, a blended body with a round tail and its wing, both sides of a rounding |
| `enters` | `part` runs into `host`. The reader joins them. | a straight root in a fuselage, a fin on a wing, a tail on a boom |

`lands_on` holds the `trace` of the edge: a list of patches of the host, each with a curve in its `u` and `v`; it is empty where it is not worked out. The host itself comes whole. `within` is how far the edge may be from the host's surface.

Where two parts meet, their joint is `enters`. If it is rounded, the surface of that is a part of the kind `rounding`. It lands on both of them, and what they have between it and the seam is no longer outside.

## 7. Tolerance

- `tolerance`: how far a patch may be from the definition of its shape. Airfoils given by a formula or by points, super-ellipses and lines that are no splines are fitted that closely. It is 0.01 mm unless a project asks for another; every file says which.
- An airfoil given by points is the one that bends as evenly as it can while it passes no point by more than 1/30000 of its chord, 0.01 mm where that is 300 mm. The points of a file are rounded, and a curve through every one of them shows that as ripples at the nose.
- Edges that are one have the same degree, knots and control points: bit for bit in one frame. Between two frames they differ by what `double` rounds when the matrices are applied, far less than the 1e-7 mm within which OpenCASCADE takes two points for one.
- `lands_on`: 0.02 mm.

Why 0.01 mm: it is a tenth of what composite moulds and blades are made to, about ±0.1 mm ([large milled tooling](https://compositesworld.com/articles/big-machines-small-tolerances), [model rotor blades](https://cordis.europa.eu/project/id/338543/reporting)). Milling to ±0.025 mm needs 0.001 mm. The points that a section takes, a cubic curve through evenly spread places:

| Section | 0.1 mm | 0.01 mm | 0.001 mm |
|---|---|---|---|
| NACA 2412, chord 200 mm | 13 | 33 | 81 |
| NACA 2412, chord 1000 mm | 25 | 65 | 257 |
| Super-ellipse with exponent 4, 90 × 80 mm | 33 | 49 | 81 |
| Super-ellipse with exponent 4, 300 × 250 mm | 33 | 65 | 97 |

OpenCASCADE works on 0.01 mm as fast as on 0.02 mm. Two bodies on one core, a cut being a half taken off by a plane:

| Body | Tolerance | Points | Solid | Cut |
|---|---|---|---|---|
| Super-ellipses, 540 mm long, with a dome | 0.01 mm | 759 | 40 ms | 0.45 s |
| | 0.02 mm | 649 | 10 ms | 0.42 s |
| Rounded rectangles, 800 mm long, with a dome and a rounded end | 0.01 mm | 1320 | 50 ms | 0.14 s |
| | 0.02 mm | 968 | 27 ms | 0.11 s |

## 8. Skeleton

What a program needs beside the surface to work on a part. `stations` name a patch and the `v` they stand at.

| Part | `stations` | `lines` |
|---|---|---|
| Body, pod or boom through sections | `position`, `rotation` and `profile`: its shape and sizes | |
| Body by three lines | `position` | `top`, `bottom`, `side` |
| Blended body | `position` | `top`, `bottom`, `front`, `rear` |
| Lifting surface | `leading_edge`, `chord`, `twist` | `leading_edge`, `trailing_edge` |
| Tip, winglet, root | | `leading_edge`, `trailing_edge` |

A `profile` is a `shape` and its sizes, in the plane of the section around its middle:

| `shape` | Sizes |
|---|---|
| `point` | |
| `circle` | `diameter` |
| `ellipse` | `width`, `height` |
| `super_ellipse` | `width`, `height`, `top_n`, `bottom_n` |
| `rectangle` | `width`, `height`, `corner_radius` |
| `trapezoid` | `top_width`, `bottom_width`, `height`, `corner_radius` |
| `triangle`, and `triangle_down` with its tip below | `base_width`, `height`, `corner_radius` |
| `polygon` | `y0`, `z0`, `radius0` and on, for each corner |

A lifting surface also holds its `controls`: the `component` of each, the `span` it takes and the two points of its `hinge`. The surface comes whole; a reader that needs a control on its own cuts it there.

## 9. How each shape comes out

| Shape | Patches |
|---|---|
| Sections (fuselage, pod, boom) | One around curved outlines, split at sharp corners; one along each flat and each corner of outlines that have them. Along the body it is cubic, so that its bend has no steps at the sections; straight, it has a patch between each two. Domes and rounded ends are patches of their own. |
| Three lines | One, split along sharp corners, and across where a line has a corner or runs square to the length |
| Blended wing | One above and one below from wing to wing, split along corners of its top and its bottom line, and across where an edge has a corner or runs square to the span. One more on the flat of a cut nose, which runs into a point at the wing. |
| Lifting surface | One, split where a corner is, where its rounding starts and ends, and where an airfoil starts to change into another |
| Raked tip, winglet, tip along guides | One, sharing the edge of the wing's tip. Its airfoil goes on changing at first as it does along the wing, and is that of the wing's tip again where it ends. |
| Round and sharp tip | One over a round edge, two that meet at a sharp one |
| Straight, continuous and blended root | One, from the wing's root to the plane of symmetry or into the body. The airfoil of a continuous and of a blended one goes on changing at first as it does along the wing, and is that of the wing's root again where it closes. |
| Rounding | One behind the other along the seam, which closes: one for each stretch in which a ball that rolls along there touches the same surface or turns around the same sharp edge. `u0` lands on what the part stands on and `u1` on the part. One of degree 5 in `u`: it starts and ends where the ball touches and leaves both parts as they bend there, so it lies a little farther in than the ball, by 6 % of the radius between two planes that stand square to each other. Where the ball all but stops to turn, as around a sharp nose, there is a patch of its own, of degree 5 both ways: it leaves both parts and the patches beside it as they bend there, has the least change of its bend between them, and the radius only nearly. Where none is smooth, beside a jump in how a part bends, the rounding keeps nearer to the ball and leaves the parts only as they lie there. In a hollow too narrow for the ball it touches both sides, and its edge spans the bottom. Near given places the ball gets smaller: beside a trailing edge, for the rounding to end there and not to turn around it. |
| Root tangent to its body | One of degree 5 in `v`. Its six rows of points are the landing line, two that follow the body's direction and bend, two that follow the wing's, and the wing's section. |

Where a wing is carried on, by any of these or by a blended body, an open trailing edge stays as far open as there: one that opens along the wing would have its two sides cross on the way back.

On a lifting surface and what carries its section on, a place is found without searching: `u` is the root of the share of the chord that it lies behind the leading edge, above 0 on the upper side of one towards +Y and on the lower side of one towards -Y, and `v` of a lifting surface is how far y goes along the span. By the root a round nose is smooth.

A round or a sharp tip closes its wing from side to side, so its `u` runs along the chord as there and its `v` over the edge: `v0` is the half of the wing's edge where `u` is above 0, `v1` the other half turned around. These are the same curves in other pieces, equal within what `double` rounds. A blended body takes the edge of its wing in pieces too, one above and one below. With a round tail its `u` is another there, and it `lands_on` the wing.

## 10. Not part of it

Meshes, deflected controls, holes and covers, equipment, masses, materials, and the parameters a shape was made from.

## 11. To be settled by measuring

- Whether 0.02 mm of `lands_on` is sewn reliably by OpenCASCADE.
- How closely the normals on both sides of an edge that is not sharp have to agree.
- The `trace` of `lands_on`. No program reads one yet, so none is written: it comes with the first that does.
- A root tangent to its body starts at a place along the wing where the wing's own patch goes on. There the two have the same section, equal within what `double` rounds, but the root's has more knots. For `shares_edge` the wing has to be cut there and take them.

## 12. Example

A fuselage of one segment and a root tangent to it, shortened: the wing, its other end and most of the skeleton are left out.

```json
{
  "contract": 2,
  "kernel": "0.1.0",
  "tolerance": 0.01,
  "parts": [
    {
      "id": "fuselage-1",
      "component": "fuselage-1",
      "kind": "fuselage",
      "matrix": [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1],
      "patches": [
        {"id": "fuselage-1/skin/0", "degree": [3, 2], "size": [64, 9], "knots_u": 0, "knots_v": 1, "points": 2}
      ],
      "edges": [
        {"between": ["fuselage-1/skin/0:u0", "fuselage-1/skin/0:u1"], "sharp": false}
      ],
      "ends": {"v0": "point", "v1": "flat"},
      "skeleton": {
        "stations": [
          {
            "patch": "fuselage-1/skin/0",
            "v": 0.35,
            "position": [120, 0, 4],
            "rotation": [0, 0, 0],
            "profile": {"shape": "rectangle", "width": 90, "height": 80, "corner_radius": 18}
          }
        ]
      }
    },
    {
      "id": "root-1",
      "component": "root-1",
      "kind": "root",
      "matrix": [1, 0, 0, 250, 0, 1, 0, 45, 0, 0, 1, 10, 0, 0, 0, 1],
      "patches": [
        {"id": "root-1/skin/0", "degree": [3, 5], "size": [60, 6], "knots_u": 3, "knots_v": 4, "points": 5}
      ],
      "edges": [
        {"between": ["root-1/skin/0:u0", "root-1/skin/0:u1"], "sharp": true}
      ],
      "ends": {"v0": "joined", "v1": "joined"},
      "skeleton": {}
    }
  ],
  "joints": [
    {
      "kind": "lands_on",
      "part": "root-1:v0",
      "host": "fuselage-1",
      "trace": [{"patch": "fuselage-1/skin/0", "curve": {"degree": 3, "knots": 6, "points": 7}}],
      "within": 0.02
    }
  ],
  "buffers": [
    {"offset": 0, "count": 68},
    {"offset": 544, "count": 12},
    {"offset": 640, "count": 1728},
    {"offset": 14464, "count": 64},
    {"offset": 14976, "count": 12},
    {"offset": 15072, "count": 1080},
    {"offset": 23712, "count": 64},
    {"offset": 24224, "count": 120}
  ]
}
```
