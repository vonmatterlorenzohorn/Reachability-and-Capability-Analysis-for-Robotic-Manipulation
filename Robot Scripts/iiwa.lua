ROBOT_NAME       = nil
JOINT_NAMES      = nil
TOOL_NAME        = 'Tool'
CYL_NAME         = 'Water_Tank'
ROBOT_TABLE_NAME = 'UR5_Table'
TANK_TABLE_NAME  = 'Tank_Table'
LABEL            = 'iiwa'

CYL_RADIUS   = 0.100
CYL_HEIGHT   = 0.400
TANK_TABLE_FOOTPRINT = {0.99, 0.60}
PROBE_LENGTH = 0.10

STANDOFF            = 0.010
N_ANGLE             = 24
N_HEIGHT            = 6
ARC_DEG             = 360
END_MARGIN          = 0.03
MIN_ROW_ABOVE_TABLE = 0.10
ROLL_MODE           = 'fixed'
ROLL_DEG            = 0

SEEDS      = 20
MAX_ITER   = 70
POS_TOL    = 0.0003
ANG_TOL    = 0.1
LINK_RADIUS = nil
TOOL_RADIUS = 0.045
SAFETY      = 0.015

SHOW_SOLUTIONS = true
SHOW_STEPS     = 12

-- capability map: reachability index R_i of every tank position
CAPABILITY_MAP = true
CAP_TILT_DEG   = 15   -- approach directions: surface normal plus four tilts by this angle (0 = normal only)
CAP_ROLLS      = 12   -- roll angles about each approach direction (12 = every 30 deg)
CAP_SEEDS      = 10   -- starting points per orientation; stops at the first collision-free solution

local atan2 = math.atan2 or function(y, x) return math.atan(y, x) end

function dot3(a, b) return a[1]*b[1] + a[2]*b[2] + a[3]*b[3] end
function cross(a, b) return {a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1]} end
function vsub(a, b) return {a[1]-b[1], a[2]-b[2], a[3]-b[3]} end
function vadd(a, b) return {a[1]+b[1], a[2]+b[2], a[3]+b[3]} end
function vscale(a, s) return {a[1]*s, a[2]*s, a[3]*s} end
function vlen(a) return math.sqrt(dot3(a, a)) end
function vunit(a) local l = vlen(a); return {a[1]/l, a[2]/l, a[3]/l} end
function vlerp(a, b, t) return {a[1]+t*(b[1]-a[1]), a[2]+t*(b[2]-a[2]), a[3]+t*(b[3]-a[3])} end
function copyq(q) local r = {}; for i = 1, #q do r[i] = q[i] end; return r end
function qMaxDelta(a, b)
    local m = 0
    for i = 1, #a do
        local d = math.abs(a[i] - b[i])
        if CYC and CYC[i] then d = math.abs((d + math.pi) % (2 * math.pi) - math.pi) end
        m = math.max(m, d)
    end
    return m
end
function nowMs()
    if sim.getSystemTimeInMs then return sim.getSystemTimeInMs(-1) end
    return os.clock() * 1000
end

function quatFromAxes(x, y, z)
    local m00,m01,m02 = x[1],y[1],z[1]
    local m10,m11,m12 = x[2],y[2],z[2]
    local m20,m21,m22 = x[3],y[3],z[3]
    local tr = m00 + m11 + m22
    local qx,qy,qz,qw
    if tr > 0 then
        local s = math.sqrt(tr + 1) * 2
        qw = s/4; qx = (m21-m12)/s; qy = (m02-m20)/s; qz = (m10-m01)/s
    elseif m00 > m11 and m00 > m22 then
        local s = math.sqrt(1 + m00 - m11 - m22) * 2
        qw = (m21-m12)/s; qx = s/4; qy = (m01+m10)/s; qz = (m02+m20)/s
    elseif m11 > m22 then
        local s = math.sqrt(1 + m11 - m00 - m22) * 2
        qw = (m02-m20)/s; qx = (m01+m10)/s; qy = s/4; qz = (m12+m21)/s
    else
        local s = math.sqrt(1 + m22 - m00 - m11) * 2
        qw = (m10-m01)/s; qx = (m02+m20)/s; qy = (m12+m21)/s; qz = s/4
    end
    return {qx, qy, qz, qw}
end

function rodrigues(a, th)
    local c, s = math.cos(th), math.sin(th)
    local t = 1 - c
    local x, y, z = a[1], a[2], a[3]
    return {t*x*x + c,   t*x*y - s*z, t*x*z + s*y,
            t*x*y + s*z, t*y*y + c,   t*y*z - s*x,
            t*x*z - s*y, t*y*z + s*x, t*z*z + c}
end
function mmul3(A, B)
    return {A[1]*B[1] + A[2]*B[4] + A[3]*B[7], A[1]*B[2] + A[2]*B[5] + A[3]*B[8], A[1]*B[3] + A[2]*B[6] + A[3]*B[9],
            A[4]*B[1] + A[5]*B[4] + A[6]*B[7], A[4]*B[2] + A[5]*B[5] + A[6]*B[8], A[4]*B[3] + A[5]*B[6] + A[6]*B[9],
            A[7]*B[1] + A[8]*B[4] + A[9]*B[7], A[7]*B[2] + A[8]*B[5] + A[9]*B[8], A[7]*B[3] + A[8]*B[6] + A[9]*B[9]}
end
function mvec3(A, v)
    return {A[1]*v[1] + A[2]*v[2] + A[3]*v[3], A[4]*v[1] + A[5]*v[2] + A[6]*v[3], A[7]*v[1] + A[8]*v[2] + A[9]*v[3]}
end

function solve6(A, b)
    for c = 1, 6 do
        local piv, best = c, math.abs(A[c][c])
        for r = c + 1, 6 do if math.abs(A[r][c]) > best then piv, best = r, math.abs(A[r][c]) end end
        if best < 1e-14 then return nil end
        if piv ~= c then A[c], A[piv] = A[piv], A[c]; b[c], b[piv] = b[piv], b[c] end
        for r = c + 1, 6 do
            local f = A[r][c] / A[c][c]
            if f ~= 0 then
                for k = c, 6 do A[r][k] = A[r][k] - f * A[c][k] end
                b[r] = b[r] - f * b[c]
            end
        end
    end
    local x = {}
    for r = 6, 1, -1 do
        local s = b[r]
        for k = r + 1, 6 do s = s - A[r][k] * x[k] end
        x[r] = s / A[r][r]
    end
    return x
end

function eigSym6(M)
    local a = {}
    for i = 1, 6 do a[i] = {}; for j = 1, 6 do a[i][j] = M[i][j] end end
    for sweep = 1, 40 do
        local off = 0
        for p = 1, 5 do for q = p + 1, 6 do off = off + a[p][q] * a[p][q] end end
        if off < 1e-22 then break end
        for p = 1, 5 do
            for q = p + 1, 6 do
                if math.abs(a[p][q]) > 1e-18 then
                    local theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                    local t = ((theta >= 0) and 1 or -1) / (math.abs(theta) + math.sqrt(theta * theta + 1))
                    local c = 1 / math.sqrt(t * t + 1)
                    local s = t * c
                    for k = 1, 6 do
                        local akp, akq = a[k][p], a[k][q]
                        a[k][p] = c * akp - s * akq
                        a[k][q] = s * akp + c * akq
                    end
                    for k = 1, 6 do
                        local apk, aqk = a[p][k], a[q][k]
                        a[p][k] = c * apk - s * aqk
                        a[q][k] = s * apk + c * aqk
                    end
                end
            end
        end
    end
    local ev = {}
    for i = 1, 6 do ev[i] = a[i][i] end
    return ev
end

function getFloat(h, id)
    local a, b = sim.getObjectFloatParameter(h, id)
    if b ~= nil then return b end
    return a
end

function readBBox(h)
    local ok, bb = pcall(function()
        return {getFloat(h, sim.objfloatparam_objbbox_min_x), getFloat(h, sim.objfloatparam_objbbox_max_x),
                getFloat(h, sim.objfloatparam_objbbox_min_y), getFloat(h, sim.objfloatparam_objbbox_max_y),
                getFloat(h, sim.objfloatparam_objbbox_min_z), getFloat(h, sim.objfloatparam_objbbox_max_z)}
    end)
    if not ok or type(bb) ~= 'table' then return nil end
    for i = 1, 6 do if type(bb[i]) ~= 'number' or bb[i] ~= bb[i] then return nil end end
    if bb[2] - bb[1] < 1e-4 or bb[4] - bb[3] < 1e-4 or bb[6] - bb[5] < 1e-4 then return nil end
    return bb
end

function makeBox(name, fallbackTopZ, fallbackFootprint)
    local ok, h = pcall(sim.getObjectHandle, name)
    if not ok or h == -1 then
        print("NOTE: object '" .. name .. "' not found; it is not checked for collisions.")
        return nil
    end
    local m = sim.getObjectMatrix(h, -1)
    local box = {o = {m[4], m[8], m[12]}, ax = {m[1], m[5], m[9]}, ay = {m[2], m[6], m[10]}, az = {m[3], m[7], m[11]}}
    local bb = readBBox(h)
    local src
    if bb then
        box.minx, box.maxx, box.miny, box.maxy, box.minz, box.maxz = bb[1], bb[2], bb[3], bb[4], bb[5], bb[6]
        box.hasFootprint = true
        src = 'size read from the scene'
    else
        box.maxz = fallbackTopZ - box.o[3]
        box.minz = box.maxz - 2
        if fallbackFootprint then
            box.minx, box.maxx = -fallbackFootprint[1]/2, fallbackFootprint[1]/2
            box.miny, box.maxy = -fallbackFootprint[2]/2, fallbackFootprint[2]/2
            box.hasFootprint = true
            src = 'size from the settings, top height assumed'
        else
            src = 'top height assumed, footprint unknown so the whole plane counts'
        end
    end
    box.topZ = box.o[3] + box.az[3] * box.maxz
    print(string.format("%s: top at z = %.3f m (%s).", name, box.topZ, src))
    return box
end

function boxRoom(box, p, need)
    local d = vsub(p, box.o)
    local lx, ly, lz = dot3(d, box.ax), dot3(d, box.ay), dot3(d, box.az)
    if box.hasFootprint then
        if lx < box.minx - need or lx > box.maxx + need or ly < box.miny - need or ly > box.maxy + need then
            return 1e9
        end
    end
    return lz - box.maxz - need
end

function findJoints(h, out)
    local i = 0
    while true do
        local c = sim.getObjectChild(h, i)
        if c == nil or c == -1 then break end
        if sim.getObjectType(c) == sim.object_joint_type then
            if sim.getJointType(c) == sim.joint_revolute_subtype then out[#out + 1] = c end
        end
        findJoints(c, out)
        i = i + 1
    end
end

function sceneJoints()
    local all = {}
    local ok = pcall(function()
        local i = 0
        while true do
            local h = sim.getObjects(i, sim.object_joint_type)
            if h == nil or h == -1 then break end
            all[#all + 1] = h
            i = i + 1
        end
    end)
    if not ok or #all == 0 then
        all = {}
        pcall(function() all = sim.getObjectsInTree(sim.handle_scene, sim.object_joint_type) end)
    end
    local out = {}
    for _, h in ipairs(all) do
        if sim.getJointType(h) == sim.joint_revolute_subtype then
            local d, p = 0, sim.getObjectParent(h)
            while p ~= -1 and p ~= nil do d = d + 1; p = sim.getObjectParent(p) end
            out[#out + 1] = {h = h, d = d}
        end
    end
    table.sort(out, function(a, b) return a.d < b.d end)
    local res = {}
    for i, e in ipairs(out) do res[i] = e.h end
    return res
end

local cos, sin, sqrt = math.cos, math.sin, math.sqrt
local FA, FO = {}, {}
for i = 1, 10 do FA[i] = {0, 0, 0}; FO[i] = {0, 0, 0} end

function fk(q)
    local r1, r2, r3, r4, r5, r6, r7, r8, r9 = 1, 0, 0, 0, 1, 0, 0, 0, 1
    local tx, ty, tz = 0, 0, 0
    for i = 1, NJ do
        local ax, or0 = AX[i], OR[i]
        local x, y, z = ax[1], ax[2], ax[3]
        local px, py, pz = or0[1], or0[2], or0[3]
        local a, o = FA[i], FO[i]
        a[1] = r1*x + r2*y + r3*z
        a[2] = r4*x + r5*y + r6*z
        a[3] = r7*x + r8*y + r9*z
        o[1] = r1*px + r2*py + r3*pz + tx
        o[2] = r4*px + r5*py + r6*pz + ty
        o[3] = r7*px + r8*py + r9*pz + tz
        local th = q[i] - Q0[i]
        local c, s = cos(th), sin(th)
        local t = 1 - c
        local m1, m2, m3 = t*x*x + c,   t*x*y - s*z, t*x*z + s*y
        local m4, m5, m6 = t*x*y + s*z, t*y*y + c,   t*y*z - s*x
        local m7, m8, m9 = t*x*z - s*y, t*y*z + s*x, t*z*z + c
        local ux = px - (m1*px + m2*py + m3*pz)
        local uy = py - (m4*px + m5*py + m6*pz)
        local uz = pz - (m7*px + m8*py + m9*pz)
        tx = tx + r1*ux + r2*uy + r3*uz
        ty = ty + r4*ux + r5*uy + r6*uz
        tz = tz + r7*ux + r8*uy + r9*uz
        r1, r2, r3, r4, r5, r6, r7, r8, r9 =
            r1*m1 + r2*m4 + r3*m7, r1*m2 + r2*m5 + r3*m8, r1*m3 + r2*m6 + r3*m9,
            r4*m1 + r5*m4 + r6*m7, r4*m2 + r5*m5 + r6*m8, r4*m3 + r5*m6 + r6*m9,
            r7*m1 + r8*m4 + r9*m7, r7*m2 + r8*m5 + r9*m8, r7*m3 + r8*m6 + r9*m9
    end
    return {r1, r2, r3, r4, r5, r6, r7, r8, r9}, {tx, ty, tz}, FA, FO
end

local MAX_STEP, W_ROT = 0.25, 0.3
local JS = {{}, {}, {}, {}, {}, {}}
local AS = {{}, {}, {}, {}, {}, {}}
local BS, ES = {}, {}

function dlsStep(lock, lam2, dq)
    for r = 1, 6 do
        local Jr = JS[r]
        for c = r, 6 do
            local Jc = JS[c]
            local s = 0
            for i = 1, NJ do if not lock[i] then s = s + Jr[i] * Jc[i] end end
            AS[r][c] = s
            AS[c][r] = s
        end
        AS[r][r] = AS[r][r] + lam2
        BS[r] = ES[r]
    end
    local y = solve6(AS, BS)
    if not y then return false end
    for i = 1, NJ do
        if lock[i] then dq[i] = 0
        else
            dq[i] = JS[1][i]*y[1] + JS[2][i]*y[2] + JS[3][i]*y[3] + JS[4][i]*y[4] + JS[5][i]*y[5] + JS[6][i]*y[6]
        end
    end
    return true
end

local NOLOCK = {}

-- rotation axis if the probe frame is turned by about 180 deg against the target, otherwise nil
function flipAxis(R, tu, tw, tv)
    local cur = {mvec3(R, U0), mvec3(R, W0)}
    cur[3] = cross(cur[1], cur[2])
    local tgt = {tu, tw, tv}
    local trace, best, axis = 0, 0, nil
    for k = 1, 3 do
        local c, t = cur[k], tgt[k]
        trace = trace + c[1]*t[1] + c[2]*t[2] + c[3]*t[3]
        local s = {c[1] + t[1], c[2] + t[2], c[3] + t[3]}
        local n = sqrt(s[1]*s[1] + s[2]*s[2] + s[3]*s[3])
        if n > best then best, axis = n, {s[1]/n, s[2]/n, s[3]/n} end
    end
    if trace > 1 then return nil end
    return axis
end

function ikSolve(qStart, tg, maxIter, limited)
    local q = {}
    for i = 1, NJ do q[i] = qStart[i] end
    local fixed = (ROLL_MODE == 'fixed')
    local pe, ae = 1e9, 1e9
    local posTol, angTol = POS_TOL * 0.5, math.rad(ANG_TOL) * 0.5
    local tp, tu, tw, tv = tg.pos, tg.u, tg.w, tg.v
    local dq, dq2 = {}, {}
    for it = 1, maxIter + 1 do
        local R, t, a, o = fk(q)
        local px = R[1]*P0[1] + R[2]*P0[2] + R[3]*P0[3] + t[1]
        local py = R[4]*P0[1] + R[5]*P0[2] + R[6]*P0[3] + t[2]
        local pz = R[7]*P0[1] + R[8]*P0[2] + R[9]*P0[3] + t[3]
        local ux = R[1]*U0[1] + R[2]*U0[2] + R[3]*U0[3]
        local uy = R[4]*U0[1] + R[5]*U0[2] + R[6]*U0[3]
        local uz = R[7]*U0[1] + R[8]*U0[2] + R[9]*U0[3]
        local epx, epy, epz = tp[1] - px, tp[2] - py, tp[3] - pz
        local erx, ery, erz
        if fixed then
            local wx = R[1]*W0[1] + R[2]*W0[2] + R[3]*W0[3]
            local wy = R[4]*W0[1] + R[5]*W0[2] + R[6]*W0[3]
            local wz = R[7]*W0[1] + R[8]*W0[2] + R[9]*W0[3]
            local vx, vy, vz = uy*wz - uz*wy, uz*wx - ux*wz, ux*wy - uy*wx
            erx = 0.5 * ((uy*tu[3] - uz*tu[2]) + (wy*tw[3] - wz*tw[2]) + (vy*tv[3] - vz*tv[2]))
            ery = 0.5 * ((uz*tu[1] - ux*tu[3]) + (wz*tw[1] - wx*tw[3]) + (vz*tv[1] - vx*tv[3]))
            erz = 0.5 * ((ux*tu[2] - uy*tu[1]) + (wx*tw[2] - wy*tw[1]) + (vx*tv[2] - vy*tv[1]))
        else
            erx, ery, erz = tu[1] - ux, tu[2] - uy, tu[3] - uz
        end
        pe = sqrt(epx*epx + epy*epy + epz*epz)
        ae = sqrt(erx*erx + ery*ery + erz*erz)
        if pe < posTol and ae < angTol then
            local flip = fixed and flipAxis(R, tu, tw, tv)
            if not flip then return q, true, pe, ae end
            -- the orientation error is also zero for a probe turned by exactly 180 deg: push it away
            erx, ery, erz, ae = 0.3*flip[1], 0.3*flip[2], 0.3*flip[3], 0.3
        end
        if it > maxIter then break end

        for i = 1, NJ do
            local ai = a[i]
            local a1, a2, a3 = ai[1], ai[2], ai[3]
            local oi = o[i]
            local d1, d2, d3 = px - oi[1], py - oi[2], pz - oi[3]
            JS[1][i] = a2*d3 - a3*d2
            JS[2][i] = a3*d1 - a1*d3
            JS[3][i] = a1*d2 - a2*d1
            if fixed then
                JS[4][i], JS[5][i], JS[6][i] = W_ROT*a1, W_ROT*a2, W_ROT*a3
            else
                JS[4][i] = W_ROT * (a2*uz - a3*uy)
                JS[5][i] = W_ROT * (a3*ux - a1*uz)
                JS[6][i] = W_ROT * (a1*uy - a2*ux)
            end
        end
        ES[1], ES[2], ES[3] = epx, epy, epz
        ES[4], ES[5], ES[6] = W_ROT*erx, W_ROT*ery, W_ROT*erz
        local lam = 0.004 + 0.08 * math.min(1, pe + W_ROT * ae)
        local lam2 = lam * lam
        if not dlsStep(NOLOCK, lam2, dq) then break end
        local mx = 0
        for i = 1, NJ do
            local v = dq[i]
            if v < 0 then v = -v end
            if v > mx then mx = v end
        end
        if mx ~= mx then break end
        if limited then
            local lock, any = nil, false
            for i = 1, NJ do
                local nq = q[i] + dq[i]
                if nq < LO[i] or nq > HI[i] then
                    lock = lock or {}
                    lock[i] = true
                    any = true
                end
            end
            if any then
                for i = 1, NJ do ES[i] = ES[i] end
                if not dlsStep(lock, lam2, dq2) then break end
                for i = 1, NJ do
                    if lock[i] then dq2[i] = (dq[i] > 0) and (HI[i] - q[i]) or (LO[i] - q[i]) end
                end
                dq = dq2
                dq2 = {}
                mx = 0
                for i = 1, NJ do
                    local v = dq[i]
                    if v < 0 then v = -v end
                    if v > mx then mx = v end
                end
            end
        end
        local sc = (mx > MAX_STEP) and (MAX_STEP / mx) or 1
        if limited then
            for i = 1, NJ do
                local nq = q[i] + dq[i] * sc
                if nq < LO[i] then nq = LO[i] elseif nq > HI[i] then nq = HI[i] end
                q[i] = nq
            end
        else
            for i = 1, NJ do q[i] = q[i] + dq[i] * sc end
        end
    end
    return q, false, pe, ae
end

local FRACTIONS = {0.25, 0.5, 0.75, 1.0}

function boxRoomXYZ(box, x, y, z, need)
    local o, ax, ay, az = box.o, box.ax, box.ay, box.az
    local dx, dy, dz = x - o[1], y - o[2], z - o[3]
    if box.hasFootprint then
        local lx = dx*ax[1] + dy*ax[2] + dz*ax[3]
        local ly = dx*ay[1] + dy*ay[2] + dz*ay[3]
        if lx < box.minx - need or lx > box.maxx + need or ly < box.miny - need or ly > box.maxy + need then
            return 1e9
        end
    end
    return dx*az[1] + dy*az[2] + dz*az[3] - box.maxz - need
end

local cMin, cWhy

local function ball(x, y, z, r, skipRobotTable, isProbe)
    local need = r + SAFETY
    if robotBox and not skipRobotTable then
        local v = boxRoomXYZ(robotBox, x, y, z, need)
        if v < cMin then cMin, cWhy = v, 'the robot table' end
    end
    if tankBox then
        local v = boxRoomXYZ(tankBox, x, y, z, need)
        if v < cMin then cMin, cWhy = v, 'the tank table' end
    end
    if not isProbe and z > cylBottom - need and z < cylTop + need then
        local dx, dy = x - cylC[1], y - cylC[2]
        local v = sqrt(dx*dx + dy*dy) - CYL_RADIUS - need
        if v < cMin then cMin, cWhy = v, 'the water tank' end
    end
end

function clearanceAt(q)
    local R, t, a, o = fk(q)
    local cx = R[1]*C0[1] + R[2]*C0[2] + R[3]*C0[3] + t[1]
    local cy = R[4]*C0[1] + R[5]*C0[2] + R[6]*C0[3] + t[2]
    local cz = R[7]*C0[1] + R[8]*C0[2] + R[9]*C0[3] + t[3]
    local px = R[1]*P0[1] + R[2]*P0[2] + R[3]*P0[3] + t[1]
    local py = R[4]*P0[1] + R[5]*P0[2] + R[6]*P0[3] + t[2]
    local pz = R[7]*P0[1] + R[8]*P0[2] + R[9]*P0[3] + t[3]
    cMin, cWhy = 1e9, nil

    for k = 1, NJ - 1 do
        local A, B = o[k], o[k + 1]
        local ax, ay, az = A[1], A[2], A[3]
        local dx, dy, dz = B[1] - ax, B[2] - ay, B[3] - az
        local skip = (k == 1)
        if dx*dx + dy*dy + dz*dz > 1e-8 then
            for i = 1, 4 do
                local f = FRACTIONS[i]
                ball(ax + f*dx, ay + f*dy, az + f*dz, LINK_RADIUS, skip)
            end
        else
            ball(ax, ay, az, LINK_RADIUS, skip)
        end
        if cMin < 0 then return cMin, cWhy end
    end
    local W = o[NJ]
    ball(W[1], W[2], W[3], TOOL_RADIUS)
    ball(0.5*(W[1] + cx), 0.5*(W[2] + cy), 0.5*(W[3] + cz), TOOL_RADIUS)
    ball(cx, cy, cz, 0.022)
    ball(0.5*(cx + px), 0.5*(cy + py), 0.5*(cz + pz), 0.020, false, true)
    ball(px, py, pz, 0.010, false, true)
    return cMin, cWhy
end

function capability(q)
    local R, t, a, o = fk(q)
    local pr = mvec3(R, P0)
    local p = {pr[1] + t[1], pr[2] + t[2], pr[3] + t[3]}
    local J = {{}, {}, {}, {}, {}, {}}
    for i = 1, NJ do
        local lin = cross(a[i], vsub(p, o[i]))
        J[1][i], J[2][i], J[3][i] = lin[1], lin[2], lin[3]
        J[4][i], J[5][i], J[6][i] = a[i][1], a[i][2], a[i][3]
    end
    local A = {}
    for r = 1, 6 do
        A[r] = {}
        for c = 1, 6 do
            local s = 0
            for i = 1, NJ do s = s + J[r][i] * J[c][i] end
            A[r][c] = s
        end
    end
    local ev = eigSym6(A)
    local prod, mn = 1, 1e9
    for i = 1, 6 do
        local l = math.max(ev[i], 0)
        prod = prod * l
        mn = math.min(mn, l)
    end
    local margin = 1e9
    for i = 1, NJ do
        local range = HI[i] - LO[i]
        if range > 1e-6 then margin = math.min(margin, math.min(q[i] - LO[i], HI[i] - q[i]) / range) end
    end
    return math.sqrt(prod), math.sqrt(mn), margin
end

function randomSeed()
    local s = {}
    for i = 1, NJ do s[i] = SLO[i] + math.random() * (SHI[i] - SLO[i]) end
    return s
end

function analysePose(idx)
    local P = POSES[idx]
    local tg = {pos = P.pos, u = P.n, w = P.w, v = P.v}
    local seeds = {copyq(Q0)}
    if lastBest then seeds[#seeds + 1] = copyq(lastBest) end
    while #seeds < SEEDS do seeds[#seeds + 1] = randomSeed() end

    local valid, converged, hitWhy = {}, 0, {}
    local tried, bestPe = 0, 1e9
    for _, s in ipairs(seeds) do
        tried = tried + 1
        local q, ok, pe = ikSolve(s, tg, MAX_ITER, true)
        bestPe = math.min(bestPe, pe)
        if ok then
            converged = converged + 1
            local c, why = clearanceAt(q)
            if c >= 0 then valid[#valid + 1] = q else hitWhy[why or '?'] = (hitWhy[why or '?'] or 0) + 1 end
        end
        if tried >= 8 and converged == 0 and bestPe > 0.03 then break end
    end

    local res = {status = 'unreachable', nsol = 0, succ = 0, w = 0, smin = 0, margin = 0, q = nil, hit = hitWhy}
    if #valid > 0 then
        res.status = 'reachable'
        res.succ = #valid / tried
        local bestW, bi = -1, 1
        local clusters = {}
        for i, q in ipairs(valid) do
            local w, smin, margin = capability(q)
            if w > bestW then bestW, bi = w, i; res.smin, res.margin = smin, margin end
            local newc = true
            for _, c in ipairs(clusters) do if qMaxDelta(c, q) < 0.5 then newc = false; break end end
            if newc then clusters[#clusters + 1] = q end
        end
        res.w, res.q, res.nsol, res.alts = bestW, valid[bi], #clusters, valid
        lastBest = valid[bi]
    elseif converged > 0 then
        res.status = 'collision'
    else

        local freeOk, bestEx, bestJ = false, 1e9, 0
        for k = 1, 5 do
            local qf, ok = ikSolve(randomSeed(), tg, MAX_ITER, false)
            if ok then
                freeOk = true
                local ex, jj = 0, 0
                for i = 1, NJ do
                    local e = 1e9
                    for w = -1, 1 do
                        local v = qf[i] + w * 2 * math.pi
                        e = math.min(e, math.max(LO[i] - v, v - HI[i], 0))
                    end
                    if e > ex then ex, jj = e, i end
                end
                if ex < bestEx then bestEx, bestJ = ex, jj end
            end
        end
        res.limJoint, res.limExcess = bestJ, bestEx
        res.status = freeOk and 'limits' or 'unreachable'
    end
    return res
end

-- approach directions of one position: the surface normal, then tilted about both other probe axes
function approachFrames(P)
    local frames = {{u = P.n, w = P.w}}
    if CAP_TILT_DEG > 0 then
        for _, axis in ipairs({P.w, P.v}) do
            for _, sign in ipairs({1, -1}) do
                local R = rodrigues(axis, sign * math.rad(CAP_TILT_DEG))
                frames[#frames + 1] = {u = mvec3(R, P.n), w = mvec3(R, P.w)}
            end
        end
    end
    return frames
end

-- one orientation bin: a collision-free solution within the joint limits, or nil
function findSolution(tg, warm)
    local converged, bestPe = 0, 1e9
    for k = 1, CAP_SEEDS do
        local q, ok, pe = ikSolve(warm[k] or randomSeed(), tg, MAX_ITER, true)
        bestPe = math.min(bestPe, pe)
        if ok then
            converged = converged + 1
            if clearanceAt(q) >= 0 then return q end
        end
        if k >= 6 and converged == 0 and bestPe > 0.03 then break end
    end
    return nil
end

-- R_i over all orientation bins, and the share of roll angles reached with the probe kept normal
function reachIndex(idx, neighbour)
    local P, res = POSES[idx], RESULTS[idx]
    local frames = approachFrames(P)
    local hit, hitNormal, found = 0, 0, res.q
    for a, F in ipairs(frames) do
        local last = nil
        for k = 0, CAP_ROLLS - 1 do
            local q = nil
            if a == 1 and k == 0 then
                q = res.q                       -- nominal orientation: same answer as the reachability map
            else
                local w = mvec3(rodrigues(F.u, k * 2 * math.pi / CAP_ROLLS), F.w)
                local warm = {}
                for _, s in ipairs({last or false, res.q or false, found or false, neighbour or false}) do
                    if s then warm[#warm + 1] = s end
                end
                q = findSolution({pos = P.pos, u = F.u, w = w, v = cross(F.u, w)}, warm)
            end
            if q then
                last, found = q, q
                hit = hit + 1
                if a == 1 then hitNormal = hitNormal + 1 end
            end
        end
    end
    return hit / (#frames * CAP_ROLLS), hitNormal / CAP_ROLLS, found
end

function capabilityMap()
    if ROLL_MODE ~= 'fixed' then
        print("NOTE: the capability map needs ROLL_MODE = 'fixed'; it is skipped.")
        CAPABILITY_MAP = false
        return
    end
    local nDir = (CAP_TILT_DEG > 0) and 5 or 1
    print(string.format("Capability map: %d approach directions x %d roll angles = %d orientations per position (tilt %.0f deg) ...",
          nDir, CAP_ROLLS, nDir * CAP_ROLLS, CAP_TILT_DEG))
    local neighbour = nil
    for idx = 1, #POSES do
        local ri, rn, q = reachIndex(idx, neighbour)
        RESULTS[idx].ri, RESULTS[idx].riNormal = ri, rn
        neighbour = q or neighbour
        if idx % N_ANGLE == 0 then print(string.format("  capability map: %d of %d positions done", idx, #POSES)) end
    end
end

function reportCapabilityMap()
    local sum, sumN, lo, hi, rescued, any = 0, 0, 1, 0, 0, 0
    for _, R in ipairs(RESULTS) do
        sum, sumN = sum + R.ri, sumN + R.riNormal
        lo, hi = math.min(lo, R.ri), math.max(hi, R.ri)
        if R.ri > 0 then any = any + 1 end
        if R.ri > 0 and R.status ~= 'reachable' then rescued = rescued + 1 end
    end
    local N = #RESULTS
    print("Reachability index R_i in % (top row first, same column order as the pose map):")
    for j = N_HEIGHT, 1, -1 do
        local line = {}
        for kk = 1, N_ANGLE do line[#line + 1] = string.format('%3.0f', 100 * RESULTS[(j - 1) * N_ANGLE + kk].ri) end
        print(string.format("  row %d (z = %.3f): %s", j, POSES[(j - 1) * N_ANGLE + 1].pos[3], table.concat(line, ' ')))
    end
    print(string.format("Mean R_i over all %d positions: %.1f %% (min %.0f, max %.0f). Probe kept normal, roll only: %.1f %%.",
          N, 100 * sum / N, 100 * lo, 100 * hi, 100 * sumN / N))
    print(string.format("Positions with R_i > 0: %d. Of these, not reachable at the nominal orientation: %d.", any, rescued))
    print(string.format("SUMMARY_CAPABILITY,%s,mean R_i %.1f%%,normal only %.1f%%,positions with R_i>0 %d,rescued %d",
          LABEL, 100 * sum / N, 100 * sumN / N, any, rescued))
end

COLOURS = {reachable = {0.10, 0.75, 0.20}, collision = {1.00, 0.50, 0.00},
           limits = {0.20, 0.40, 1.00}, unreachable = {0.90, 0.10, 0.10}, pending = {0.6, 0.6, 0.6}}
MARKS = {reachable = 'o', collision = 'c', limits = 'l', unreachable = 'x'}

function colourPose(idx, status)
    local h = POSES[idx].arrow
    if h then pcall(sim.setShapeColor, h, nil, sim.colorcomponent_ambient_diffuse, COLOURS[status]) end
end

function setQ(q) for i = 1, NJ do sim.setJointPosition(joints[i], q[i]) end end
function getQ() local q = {}; for i = 1, NJ do q[i] = sim.getJointPosition(joints[i]) end; return q end

function abortRun(...)
    for _, line in ipairs({...}) do print(line) end
    phase = 'abort'
end

function sysCall_init()
    math.randomseed(12345)
    phase = 'abort'
    lastBest = nil
    local robot = nil
    if ROBOT_NAME then
        local ok, h = pcall(sim.getObjectHandle, ROBOT_NAME)
        if ok and h ~= -1 then robot = h end
    end
    local okc, cyl = pcall(sim.getObjectHandle, CYL_NAME)
    if not okc then return abortRun("ERROR: no object called '" .. CYL_NAME .. "'.") end
    local okt, tool = pcall(sim.getObjectHandle, TOOL_NAME)
    if not okt or tool == -1 then
        return abortRun("ERROR: no object called '" .. TOOL_NAME .. "'. Add the 10 cm probe cuboid and make it a child of the robot's last link.")
    end
    toolObj = tool

    joints = {}
    if JOINT_NAMES then
        for i, n in ipairs(JOINT_NAMES) do joints[i] = sim.getObjectHandle(n) end
    elseif robot then
        findJoints(robot, joints)
    end
    if #joints < 6 then
        joints = sceneJoints()
        print(string.format("Joints found by searching the whole scene: %d revolute joints.", #joints))
    end
    NJ = #joints
    if NJ < 6 or NJ > 8 then
        local list = {}
        for i = 1, NJ do list[i] = sim.getObjectName(joints[i]) end
        return abortRun(string.format("ERROR: found %d revolute joints in the scene (%s). A 6- or 7-joint arm is expected; delete the other robot or fill in JOINT_NAMES.", NJ, table.concat(list, ', ')))
    end
    if not LINK_RADIUS then LINK_RADIUS = (NJ >= 7) and 0.07 or 0.055 end
    local names = {}
    LO, HI, SLO, SHI, Q0, AX, OR, CYC = {}, {}, {}, {}, {}, {}, {}, {}
    for i = 1, NJ do
        sim.setJointMode(joints[i], sim.jointmode_ik, 0)
        names[i] = sim.getObjectName(joints[i])
        local cyc, iv = sim.getJointInterval(joints[i])
        CYC[i] = cyc and true or false
        if cyc then LO[i], HI[i], SLO[i], SHI[i] = -2 * math.pi, 2 * math.pi, -math.pi, math.pi
        else LO[i], HI[i] = iv[1], iv[1] + iv[2]; SLO[i], SHI[i] = LO[i], HI[i] end
        Q0[i] = sim.getJointPosition(joints[i])
        local m = sim.getObjectMatrix(joints[i], -1)
        AX[i] = vunit({m[3], m[7], m[11]})
        OR[i] = {m[4], m[8], m[12]}
    end
    print(string.format("Robot: %d revolute joints (%s).", NJ, table.concat(names, ', ')))
    local lim = {}
    for i = 1, NJ do lim[i] = string.format('%.0f', math.deg(HI[i])) end
    print("Joint limits (+/- deg, cyclic joints counted as 360): " .. table.concat(lim, ' ') .. string.format('   Arm thickness used for collisions: %.0f mm.', LINK_RADIUS * 1000))

    local mo = sim.getObjectMatrix(tool, -1)
    C0 = {mo[4], mo[8], mo[12]}
    local axes = {{mo[1], mo[5], mo[9]}, {mo[2], mo[6], mo[10]}, {mo[3], mo[7], mo[11]}}
    local bb = readBBox(tool)
    local dims = bb and {bb[2] - bb[1], bb[4] - bb[3], bb[6] - bb[5]} or {PROBE_LENGTH, 0.03, 0.03}
    local k = 1
    for i = 2, 3 do if dims[i] > dims[k] + 1e-6 then k = i end end
    U0 = vunit(axes[k])
    if dot3(U0, vsub(C0, OR[NJ])) < 0 then U0 = vscale(U0, -1) end
    local k2 = (k == 1) and 2 or 1
    local k3 = 6 - k - k2
    if dims[k3] > dims[k2] + 1e-6 then k2 = k3 end
    W0 = vunit(axes[k2])
    local half = dims[k] / 2
    P0 = vadd(C0, vscale(U0, half))
    print(string.format("Probe '%s': %.0f x %.0f x %.0f mm; tip %.0f mm beyond its centre, away from the wrist. Roll reference: second probe axis (local %s).",
          TOOL_NAME, dims[1] * 1000, dims[2] * 1000, dims[3] * 1000, half * 1000, ({'x', 'y', 'z'})[k2]))
    if not bb then print("NOTE: could not read the size of the probe; assuming " .. string.format('%.0f', PROBE_LENGTH * 1000) .. " mm.") end

    local worstP, worstA = 0, 0
    for trial = 1, 4 do
        local q = {}
        for i = 1, NJ do q[i] = math.max(LO[i], math.min(HI[i], Q0[i] + (math.random() * 2 - 1) * 0.8)) end
        setQ(q)
        local ms = sim.getObjectMatrix(tool, -1)
        local R, t = fk(q)
        local cp = mvec3(R, C0)
        worstP = math.max(worstP, vlen(vsub({cp[1] + t[1], cp[2] + t[2], cp[3] + t[3]}, {ms[4], ms[8], ms[12]})))
        local ux = mvec3(R, axes[1]); local uy = mvec3(R, axes[2])
        worstA = math.max(worstA, vlen(vsub(ux, {ms[1], ms[5], ms[9]})), vlen(vsub(uy, {ms[2], ms[6], ms[10]})))
    end
    setQ(Q0)
    print(string.format("Kinematic model check against the simulator: position %.2f mm, orientation %.3f deg.", worstP * 1000, math.deg(worstA)))
    if worstP > 0.002 or worstA > 0.01 then
        return abortRun("ERROR: the kinematic model does not match the simulator. Is '" .. TOOL_NAME .. "' a child of the robot's last link, and are all joints revolute?",
                        "       Is the robot's own child script disabled and dynamics switched off?")
    end

    cylC = sim.getObjectPosition(cyl, -1)
    local cb = readBBox(cyl)
    if cb then
        local r = math.max(cb[2] - cb[1], cb[4] - cb[3]) / 2
        local hgt = cb[6] - cb[5]
        if math.abs(r - CYL_RADIUS) > 0.005 or math.abs(hgt - CYL_HEIGHT) > 0.005 then
            print(string.format("NOTE: '%s' is %.0f mm in diameter and %.0f mm long in the scene; using that instead of the settings.", CYL_NAME, r * 2000, hgt * 1000))
        end
        CYL_RADIUS, CYL_HEIGHT = r, hgt
    end
    cylBottom, cylTop = cylC[3] - CYL_HEIGHT / 2, cylC[3] + CYL_HEIGHT / 2
    local rb = robot and sim.getObjectPosition(robot, -1) or {OR[1][1], OR[1][2], OR[1][3]}
    robotBox = makeBox(ROBOT_TABLE_NAME, rb[3], nil)
    tankBox  = makeBox(TANK_TABLE_NAME, cylBottom, TANK_TABLE_FOOTPRINT)
    local tankTop = tankBox and tankBox.topZ or cylBottom
    local dist = math.sqrt((OR[1][1] - cylC[1])^2 + (OR[1][2] - cylC[2])^2)
    print(string.format("Water tank: radius %.0f mm, from z = %.3f to %.3f m, %.2f m from the robot base axis.", CYL_RADIUS * 1000, cylBottom, cylTop, dist))
    if dist > 1.2 then print("NOTE: the tank is far from the robot; most poses will be out of reach.") end

    local zLow  = math.max(cylBottom + END_MARGIN, tankTop + MIN_ROW_ABOVE_TABLE)
    local zHigh = cylTop - END_MARGIN
    local a0 = atan2(OR[1][2] - cylC[2], OR[1][1] - cylC[1])
    local full = ARC_DEG >= 359.9
    local step = full and (ARC_DEG / N_ANGLE) or (ARC_DEG / math.max(N_ANGLE - 1, 1))
    local roll = math.rad(ROLL_DEG)
    POSES = {}
    local arrowsOk = true
    for j = 0, N_HEIGHT - 1 do
        local z = zLow + (zHigh - zLow) * j / math.max(N_HEIGHT - 1, 1)
        for kk = 0, N_ANGLE - 1 do
            local th = -ARC_DEG / 2 + kk * step
            local ang = a0 + math.rad(th)
            local c, s = math.cos(ang), math.sin(ang)
            local rad = CYL_RADIUS + STANDOFF
            local n = {-c, -s, 0}
            local up = {0, 0, 1}
            local nxu = cross(n, up)
            local w = {up[1] * math.cos(roll) + nxu[1] * math.sin(roll), up[2] * math.cos(roll) + nxu[2] * math.sin(roll), up[3] * math.cos(roll) + nxu[3] * math.sin(roll)}
            local P = {pos = {cylC[1] + rad * c, cylC[2] + rad * s, z}, n = n, w = w, v = cross(n, w), row = j + 1, col = kk + 1, theta = th}
            if arrowsOk then
                local okA, h = pcall(sim.createPureShape, 2, 16, {0.008, 0.008, 0.04}, 0)
                if okA and h and h ~= -1 then
                    local ctr = vsub(P.pos, vscale(n, 0.02))
                    sim.setObjectPosition(h, -1, ctr)
                    sim.setObjectQuaternion(h, -1, quatFromAxes(w, P.v, n))
                    pcall(sim.setShapeColor, h, nil, sim.colorcomponent_ambient_diffuse, COLOURS.pending)
                    P.arrow = h
                else
                    arrowsOk = false
                    print("NOTE: could not create the pose arrows; the analysis still runs.")
                end
            end
            POSES[#POSES + 1] = P
        end
    end
    RESULTS = {}
    showIdx, showTick = 1, 0
    startMs = nowMs()
    print(string.format("Grid: %d angles x %d rows = %d poses, z = %.3f ... %.3f m, probe %s (%s). Seeds per pose: %d.",
          N_ANGLE, N_HEIGHT, #POSES, zLow, zHigh, (ROLL_MODE == 'fixed') and 'roll prescribed (6D poses)' or 'roll free (5D poses)', 'joint limits on', SEEDS))
    print("Analysing ...  (everything is calculated now, before the robot moves; the window may stay frozen until this has finished)")
    for idx = 1, #POSES do
        local R = analysePose(idx)
        RESULTS[idx] = R
        colourPose(idx, R.status)
    end
    if CAPABILITY_MAP then capabilityMap() end
    report()
    if SHOW_SOLUTIONS and #showList > 0 then
        print("Showing the best solution of every reachable pose ... (the simulation stops by itself at the end)")
        phase = 'show'
    else
        phase = 'abort'
        print("Done.")
    end
end

function report()
    local count = {reachable = 0, collision = 0, limits = 0, unreachable = 0}
    local sw, ss, sm, sn, sc, wmin, wmax = 0, 0, 0, 0, 0, 1e9, 0
    local why = {}
    for i, R in ipairs(RESULTS) do
        count[R.status] = count[R.status] + 1
        if R.status == 'reachable' then
            sw, ss, sm, sn, sc = sw + R.w, ss + R.smin, sm + R.margin, sn + R.nsol, sc + R.succ
            wmin, wmax = math.min(wmin, R.w), math.max(wmax, R.w)
        end
        for k, v in pairs(R.hit) do why[k] = (why[k] or 0) + v end
    end
    local N = #POSES
    local nr = count.reachable
    print(string.format("Analysis finished in %.1f s.", (nowMs() - startMs) / 1000))
    print("Pose map (top row first). Columns run round the pipe from the angle given first, in steps of " ..
          string.format("%.1f deg; 0 deg = the side facing the robot.", (ARC_DEG >= 359.9) and (ARC_DEG / N_ANGLE) or (ARC_DEG / math.max(N_ANGLE - 1, 1))))
    print(string.format("  columns start at %.0f deg.   o reachable   c collision   l joint limits   x out of reach", -ARC_DEG / 2))
    for j = N_HEIGHT, 1, -1 do
        local line = {}
        for kk = 1, N_ANGLE do line[#line + 1] = MARKS[RESULTS[(j - 1) * N_ANGLE + kk].status] end
        print(string.format("  row %d (z = %.3f):  %s", j, POSES[(j - 1) * N_ANGLE + 1].pos[3], table.concat(line, ' ')))
    end
    print(string.format("Reachable and collision-free: %d of %d poses (%.1f %%).", nr, N, 100 * nr / N))
    print(string.format("  IK solution exists but every one collides: %d   blocked by joint limits: %d   out of reach: %d",
          count.collision, count.limits, count.unreachable))
    local cw = {}
    for k, v in pairs(why) do cw[#cw + 1] = string.format('%s (%d)', k, v) end
    if #cw > 0 then print("  collisions were with: " .. table.concat(cw, ', ')) end
    local lj, ljMax = {}, {}
    for i, R in ipairs(RESULTS) do
        if R.status == 'limits' and R.limJoint and R.limJoint > 0 then
            lj[R.limJoint] = (lj[R.limJoint] or 0) + 1
            ljMax[R.limJoint] = math.max(ljMax[R.limJoint] or 0, R.limExcess)
        end
    end
    local ljs = {}
    for j = 1, NJ do
        if lj[j] then ljs[#ljs + 1] = string.format('joint %d: %d poses (best solution still %.1f deg beyond the limit at worst)', j, lj[j], math.deg(ljMax[j])) end
    end
    if #ljs > 0 then print("  joint limits that block the poses: " .. table.concat(ljs, '; ')) end
    local mw, ms_, mm_, mn, mc = 0, 0, 0, 0, 0
    if nr > 0 then
        mw, ms_, mm_, mn, mc = sw / nr, ss / nr, sm / nr, sn / nr, sc / nr
        print(string.format("Capability over the %d reachable poses: manipulability mean %.4f (min %.4f, max %.4f), smallest singular value mean %.4f,",
              nr, mw, wmin, wmax, ms_))
        print(string.format("  distance to joint limits mean %.0f %% of the range, %.1f different solutions per pose (grows with SEEDS), %.0f %% of the starting points succeed.",
              mm_ * 200, mn, mc * 100))
    end
    print(string.format("SUMMARY,%s,%d joints,%d poses,reachable %.1f%%,collision %.1f%%,limits %.1f%%,out of reach %.1f%%,w mean %.4f,sigma_min mean %.4f,limit margin %.3f,solutions %.2f",
          LABEL, NJ, N, 100 * nr / N, 100 * count.collision / N, 100 * count.limits / N, 100 * count.unreachable / N, mw, ms_, mm_, mn))

    if CAPABILITY_MAP then reportCapabilityMap() end

    local dir = ''
    local okd, sp = pcall(sim.getStringParameter, sim.stringparam_scene_path)
    if okd and type(sp) == 'string' and sp ~= '' then dir = sp .. '/' end
    local fname = dir .. 'reachability_' .. LABEL .. '.csv'
    local f = io.open(fname, 'w')
    if f then
        local head = {'pose', 'row', 'col', 'theta_deg', 'x', 'y', 'z', 'status', 'reachable', 'n_solutions', 'success_rate', 'manipulability', 'sigma_min', 'limit_margin'}
        if CAPABILITY_MAP then head[#head + 1] = 'reach_index'; head[#head + 1] = 'reach_index_normal' end
        for i = 1, NJ do head[#head + 1] = 'q' .. i end
        f:write(table.concat(head, ',') .. '\n')
        for i, P in ipairs(POSES) do
            local R = RESULTS[i]
            local row = {i, P.row, P.col, string.format('%.1f', P.theta), string.format('%.4f', P.pos[1]), string.format('%.4f', P.pos[2]), string.format('%.4f', P.pos[3]),
                         R.status, (R.status == 'reachable') and 1 or 0, R.nsol, string.format('%.3f', R.succ), string.format('%.5f', R.w), string.format('%.5f', R.smin), string.format('%.4f', R.margin)}
            if CAPABILITY_MAP then
                row[#row + 1] = string.format('%.4f', R.ri)
                row[#row + 1] = string.format('%.4f', R.riNormal)
            end
            for j = 1, NJ do row[#row + 1] = R.q and string.format('%.4f', R.q[j]) or '' end
            f:write(table.concat(row, ',') .. '\n')
        end
        f:close()
        print("Results table written to: " .. fname)
    else
        print("NOTE: could not write " .. fname .. " (save the scene once so that it has a folder).")
    end

    showList = {}
    for i, R in ipairs(RESULTS) do if R.status == 'reachable' then showList[#showList + 1] = i end end

    PLAY = {}
    local prev = Q0
    for k, i in ipairs(showList) do
        local R = RESULTS[i]
        local best, bd = R.q, qMaxDelta(prev, R.q)
        for _, q in ipairs(R.alts) do
            local d = qMaxDelta(prev, q)
            if d < bd then best, bd = q, d end
        end
        local P = POSES[i]
        local q2, ok2 = ikSolve(prev, {pos = P.pos, u = P.n, w = P.w, v = P.v}, MAX_ITER * 2, true)
        if ok2 and clearanceAt(q2) >= 0 then
            local d = qMaxDelta(prev, q2)
            if d < bd then best, bd = q2, d end
        end
        PLAY[k], prev = best, best
    end
end

function sysCall_actuation()
    if phase == 'abort' then
        phase = 'stopped'
        sim.stopSimulation()
        return
    end
    if phase == 'stopped' or phase == 'done' then return end

    if phase == 'show' then
        if showIdx > #showList then
            setQ(Q0)
            phase = 'abort'
            print("Done.")
            return
        end
        local src = (showIdx == 1) and Q0 or PLAY[showIdx - 1]
        local tgt = PLAY[showIdx]
        local f = (showTick + 1) / SHOW_STEPS
        for i = 1, NJ do sim.setJointPosition(joints[i], src[i] + (tgt[i] - src[i]) * f) end
        showTick = showTick + 1
        if showTick >= SHOW_STEPS then showTick, showIdx = 0, showIdx + 1 end
    end
end

function sysCall_cleanup()
end
