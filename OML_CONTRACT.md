# OML contract

**Version 3.** A `.soml` file holds the finished outer surface (Outer Mold Line, OML) of an aircraft as NURBS. Any program can read it without the kernel, and none has to calculate a shape: the parameters that it was made from are not in it.

| A document has | which is |
|---|---|
| **Parts** | a body, a wing, a tip, … Each has its own place. |
| **Patches** | the NURBS surfaces of a part |
| **A skeleton** | the sections and lines that a part was made along |
| **Joints** | where two parts meet, and how |

It has no meshes, solids, holes, deflected controls, equipment, materials or masses.

## Conventions

- Lengths are in **mm**, angles in **degrees**. **X** points aft, **Y** to starboard, **Z** up.
- `matrix` is 4×4, row by row. It takes a part from its own frame to that of the aircraft.
- Normals, `du × dv`, point **out** of the part.
- `u` runs around the section, `v` along the length or the span.
- `tolerance` is how far a surface may be from the shape it stands for: 0.01 mm unless the file says otherwise.

## File

Little-endian:

| Bytes | Content |
|---|---|
| 0–3 | `SOML` |
| 4–7 | `uint32`: the version, 3 |
| 8–15 | `uint64`: the length of the JSON in bytes, with its padding |
| 16– | the JSON in UTF-8, padded with spaces to a multiple of 8 |
| then | all numbers, `float64` |

The JSON holds `contract` (the version again), `kernel` (the version that wrote the file), `tolerance`, `parts`, `joints` and `buffers`.

`buffers` lists the blocks of numbers: `offset` in bytes from the first number, `count` in numbers. Knots, points and weights are given as the index of their block in that list.

## Parts

| Field | Meaning |
|---|---|
| `id` | Unique, and the same while the shape is edited |
| `component` | The id of what the part draws in the project, which knows whether a body is a fuselage, a pod or a boom |
| `kind` | How its surface is made: `body`, `lifting_surface`, `tip`, `root` or `rounding` |
| `matrix` | Where the part stands |
| `patches` | Its surfaces |
| `edges` | Pairs of patch edges that are one: `between` names both, `sharp` says whether the surface has a crease there |
| `ends` | How it ends at `v0` and `v1`, see below |
| `skeleton` | See [Skeleton](#skeleton) |

A **mirrored part** has only `id`, `component`, `mirror_of` and `matrix`. The reflection is in its matrix, so its normals have to be turned around.

| End | Meaning |
|---|---|
| `flat` | A plane closes it. The plane is not in the file; its outline is the edge. |
| `point` | The surface runs into a point. |
| `joined` | A joint says what is there. |
| `open` | Nothing closes it. |

## Patches

A patch has an `id`, `degree` and `size` as `[u, v]`, and the blocks `knots_u`, `knots_v`, `points` and, if it is rational, `weights`.

- It is a **whole** NURBS surface, never trimmed.
- Degrees are 1 to 5. Knots are clamped and given in full: `size + degree + 1` of them.
- `points` are x, y, z in the frame of the part. `u` runs fastest.
- Inside a patch the surface is smooth (C1): **every crease is the edge of a patch.**
- No patch is periodic. One that closes around the section shares its `u0` and `u1` edges with itself.

**Names of edges:** `<patch>:u0`, `:u1`, `:v0` and `:v1`. `<part>:v0` and `<part>:v1` are the ends of a whole part, `<part>:u0` and `<part>:u1` the sides of all its patches one behind the other.

Curves are written the same way, with `degree`, `knots`, `points` and `weights`.

## Joints

| `kind` | Fields | Meaning |
|---|---|---|
| `shares_edge` | `a`, `b` | Two parts have the same edge, as a wing and its winglet. Nothing has to be cut. |
| `lands_on` | `part`, `host`, `trace`, `within` | An edge of `part` lies on the surface of `host`, as a rounding on a wing. |
| `enters` | `part`, `host` | `part` runs into `host`, as a wing into a fuselage. The reader joins them. |

- `part` of `lands_on` names an edge. What lands on several parts has a joint for each.
- `within` is how far that edge may be from the host, in mm: 0.02 for two surfaces of 0.01 each.
- `trace` may give the edge as curves in `u` and `v` on patches of the host: a list of `patch` and `curve`. It may be empty.
- The host always comes whole, also where it is covered.
- A **rounding** is a part of its own that lands on both sides. What lies between it and the line where these meet is inside.

## Skeleton

Places on the surface that a program can work from. Any of it may be missing.

| Part | `stations` hold | `lines` |
|---|---|---|
| Body through sections | `position`, `rotation`, `profile` | |
| Body drawn by lines | `position` | `top`, `bottom`, `side` |
| Body blended into its wing | `position` | `top`, `bottom`, `front`, `rear` |
| Lifting surface | `leading_edge`, `chord`, `twist` | `leading_edge`, `trailing_edge` |
| Tip, root | | `leading_edge`, `trailing_edge` |

Each station also names its `patch` and the `v` where it stands.

**Profiles** have a `shape` and its sizes, around the middle of the section:

| `shape` | Sizes |
|---|---|
| `point` | |
| `circle` | `diameter` |
| `ellipse` | `width`, `height` |
| `super_ellipse` | `width`, `height`, `top_n`, `bottom_n` |
| `rectangle` | `width`, `height`, `corner_radius` |
| `trapezoid` | `top_width`, `bottom_width`, `height`, `corner_radius` |
| `triangle`, `triangle_down` | `base_width`, `height`, `corner_radius` |
| `polygon` | `y0`, `z0`, `radius0` and on, for each corner |

**Controls** of a lifting surface are in `controls`: `component`, `span` (from and to which `v`) and `hinge` (two points inside the wing). The wing itself is not cut.

## What a reader can rely on

- Edges that are one in `edges` have the same degree, knots and points, bit for bit. Those of `shares_edge` are the same within 1e-7 mm once the matrices are applied, but may come in other pieces.
- On a lifting surface `u` is the square root of the share of the chord behind the leading edge: above 0 on the upper side of a wing towards +Y, and on the lower side of one towards -Y. `v` is how far y goes along the span.
- On a rounding `u0` lies on the host and `u1` on the part that stands on it. Across, it is the exact arc of a circle.
- An edge that is not `sharp` is smooth, except across a rounding that gets very small, as beside a trailing edge.

How many patches a shape has is not part of the contract and may change.

## Versions

Any new field and any change of meaning raises the version. A reader refuses:

- a version or a field that it does not know,
- numbers that are not finite, knots that fall and counts that do not match,
- ids that are there twice and names that lead nowhere.

## Example

A fuselage and a root that lands on it, shortened:

```json
{
  "contract": 3,
  "kernel": "0.2.0",
  "tolerance": 0.01,
  "parts": [
    {
      "id": "fuselage-1",
      "component": "fuselage-1",
      "kind": "body",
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
