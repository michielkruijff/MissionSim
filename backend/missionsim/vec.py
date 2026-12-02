"""Small tuple-based vector / quaternion helpers (pure Python floats: fast in the inner loop).

Replaces VECTORS.PAS, MiticoVectors.pas, RESTvectorcalcs.pas, DeimosDCM.pas, DeimosGetEuler.pas.
Quaternion q = (w, x, y, z) rotates body vectors to inertial:  v_i = q * v_b * q^-1.
"""
import math


def add(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
def sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def scale(a, s): return (a[0] * s, a[1] * s, a[2] * s)
def dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
def norm(a): return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def unit(a):
    n = norm(a)
    if n < 1e-300:
        return (0.0, 0.0, 0.0)
    return (a[0] / n, a[1] / n, a[2] / n)


def qmul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return (aw * bw - ax * bx - ay * by - az * bz,
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw)


def qconj(q): return (q[0], -q[1], -q[2], -q[3])


def qnorm(q):
    n = math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
    return (q[0] / n, q[1] / n, q[2] / n, q[3] / n)


def qmat(q):
    """Rotation matrix body->inertial as 3 row tuples."""
    w, x, y, z = q
    return ((1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)),
            (2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)),
            (2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)))


def mv(m, v):
    return (m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
            m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
            m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2])


def mtv(m, v):
    """Transpose(m) * v  (inertial->body when m is body->inertial)."""
    return (m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2],
            m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
            m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2])


def mat_from_cols(c0, c1, c2):
    return ((c0[0], c1[0], c2[0]), (c0[1], c1[1], c2[1]), (c0[2], c1[2], c2[2]))


def mmul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def mT(a):
    return ((a[0][0], a[1][0], a[2][0]), (a[0][1], a[1][1], a[2][1]), (a[0][2], a[1][2], a[2][2]))


def quat_from_mat(m):
    tr = m[0][0] + m[1][1] + m[2][2]
    if tr > 0:
        s = math.sqrt(tr + 1.0) * 2
        q = (0.25 * s, (m[2][1] - m[1][2]) / s, (m[0][2] - m[2][0]) / s, (m[1][0] - m[0][1]) / s)
    elif m[0][0] > m[1][1] and m[0][0] > m[2][2]:
        s = math.sqrt(1.0 + m[0][0] - m[1][1] - m[2][2]) * 2
        q = ((m[2][1] - m[1][2]) / s, 0.25 * s, (m[0][1] + m[1][0]) / s, (m[0][2] + m[2][0]) / s)
    elif m[1][1] > m[2][2]:
        s = math.sqrt(1.0 + m[1][1] - m[0][0] - m[2][2]) * 2
        q = ((m[0][2] - m[2][0]) / s, (m[0][1] + m[1][0]) / s, 0.25 * s, (m[1][2] + m[2][1]) / s)
    else:
        s = math.sqrt(1.0 + m[2][2] - m[0][0] - m[1][1]) * 2
        q = ((m[1][0] - m[0][1]) / s, (m[0][2] + m[2][0]) / s, (m[1][2] + m[2][1]) / s, 0.25 * s)
    return qnorm(q)


def quat_from_rotvec(v):
    a = norm(v)
    if a < 1e-12:
        return qnorm((1.0, 0.5 * v[0], 0.5 * v[1], 0.5 * v[2]))
    s = math.sin(0.5 * a) / a
    return (math.cos(0.5 * a), v[0] * s, v[1] * s, v[2] * s)


def rotvec_from_quat(q):
    if q[0] < 0:
        q = (-q[0], -q[1], -q[2], -q[3])
    s = math.sqrt(q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
    if s < 1e-12:
        return (2 * q[1], 2 * q[2], 2 * q[3])
    a = 2.0 * math.atan2(s, q[0])
    return (q[1] * a / s, q[2] * a / s, q[3] * a / s)


def euler321_from_mat(m):
    """yaw, pitch, roll (rad) of rotation matrix child->parent, 3-2-1 sequence."""
    yaw = math.atan2(m[1][0], m[0][0])
    pitch = -math.asin(max(-1.0, min(1.0, m[2][0])))
    roll = math.atan2(m[2][1], m[2][2])
    return yaw, pitch, roll


def quat_from_euler321(yaw, pitch, roll):
    cy, sy = math.cos(yaw / 2), math.sin(yaw / 2)
    cp, sp = math.cos(pitch / 2), math.sin(pitch / 2)
    cr, sr = math.cos(roll / 2), math.sin(roll / 2)
    return (cr * cp * cy + sr * sp * sy, sr * cp * cy - cr * sp * sy,
            cr * sp * cy + sr * cp * sy, cr * cp * sy - sr * sp * cy)


def triad(a_b, a_i, c_b, c_i):
    """Rotation matrix body->inertial aligning body axis a_b exactly with a_i and c_b as close as possible to c_i."""
    t1 = unit(a_b)
    t2 = cross(t1, c_b)
    T1 = unit(a_i)
    T2 = cross(T1, c_i)
    if norm(t2) < 1e-9 or norm(T2) < 1e-9:
        # degenerate secondary: pick any perpendicular
        alt = (1.0, 0.0, 0.0) if abs(t1[0]) < 0.9 else (0.0, 1.0, 0.0)
        t2 = cross(t1, alt)
        alt = (1.0, 0.0, 0.0) if abs(T1[0]) < 0.9 else (0.0, 1.0, 0.0)
        T2 = cross(T1, alt)
    t2 = unit(t2); T2 = unit(T2)
    t3 = cross(t1, t2); T3 = cross(T1, T2)
    return mmul(mat_from_cols(T1, T2, T3), mT(mat_from_cols(t1, t2, t3)))


AXES = {"+x": (1.0, 0.0, 0.0), "-x": (-1.0, 0.0, 0.0), "+y": (0.0, 1.0, 0.0), "-y": (0.0, -1.0, 0.0),
        "+z": (0.0, 0.0, 1.0), "-z": (0.0, 0.0, -1.0), "x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}


def axis(name):
    try:
        return AXES[str(name).strip().lower()]
    except KeyError:
        raise ValueError(f"unknown body axis '{name}' (use +x,-x,+y,-y,+z,-z)")
