-- UR5 scan planner and capability map. CoppeliaSim 4.1.
-- Non-threaded child script of a dummy called "Controller".
-- Before Play: dynamics off, the UR5's own child script disabled,
-- dummy UR5_Tip at the end of the probe.

CYL_NAME         = 'Water_Tank'
ROBOT_NAME       = 'UR5'
TIP_NAME         = 'UR5_Tip'      -- dummy at the end of the probe
TOOL_NAME        = 'Tool'         -- probe cuboid (optional, used to find the probe direction)
ROBOT_TABLE_NAME = 'UR5_Table'
TANK_TABLE_NAME  = 'Tank_Table'
TARGET_NAME      = 'UR5_Target'   -- optional; only parked on the tip so the scene's IK group stays quiet

-- tank geometry (replaced by the size of Water_Tank if the scene reports it)
CYL_RADIUS   = 0.100   -- outer diameter 200 mm
CYL_HEIGHT   = 0.400   -- pipe length 400 mm
TANK_TABLE_FOOTPRINT = {0.99, 0.60}   -- only used if the scene does not report the table size

-- scan grid
STANDOFF            = 0.010   -- probe tip to wall (m)
N_ANGLE             = 9       -- poses along the arc
N_HEIGHT            = 4       -- rows
ARC_DEG             = 120     -- arc facing the robot
END_MARGIN          = 0.03    -- keep this far from the top/bottom edge of the pipe (m)
MIN_ROW_ABOVE_TABLE = 0.08    -- lowest row is at least this far above the tank table (m)

-- motion
SCAN_STEPS     = 25     -- simulation steps between neighbouring poses (bigger = slower)
TRANSIT_STEPS  = 120    -- steps for home <-> approach and approach <-> pipe
APPROACH_DIST  = 0.12   -- approach / retreat point distance from the wall (m)
HOLD_STEPS     = 10     -- pause at home before the simulation stops itself

-- tolerances and safety
POS_TOL  = 0.0003   -- m
ANG_TOL  = 0.1      -- degrees away from perpendicular
SAFETY   = 0.015    -- extra clearance around every arm part (m)
PROBE_LENGTH = 0.10   -- only used if the size of 'Tool' cannot be read (m)
MAX_TANK_DIST = 0.80  -- refuse to plan if the tank axis is farther than this from the robot base axis (m)

-- capability map (computed before the scan is planned)
CAPABILITY_MAP      = true
CAP_N_ANGLE         = 24      -- same grid as the iiwa analysis
CAP_N_HEIGHT        = 6
CAP_ARC_DEG         = 360
CAP_ROW_ABOVE_TABLE = 0.10
CAP_TILT_DEG        = 15      -- surface normal plus four tilts, 12 rolls each = 60 orientations
CAP_NOMINAL_SEEDS   = 20
CAP_SEEDS           = 10
CAP_ITER            = 70


local atan2 = math.atan2 or function(y, x) return math.atan(y, x) end

function dot3(a, b) return a[1]*b[1] + a[2]*b[2] + a[3]*b[3] end
function cross(a, b) return {a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1]} end
function vsub(a, b) return {a[1]-b[1], a[2]-b[2], a[3]-b[3]} end
function vadd(a, b) return {a[1]+b[1], a[2]+b[2], a[3]+b[3]} end
function vscale(a, s) return {a[1]*s, a[2]*s, a[3]*s} end
function vlen(a) return math.sqrt(dot3(a, a)) end
function vunit(a) local l = vlen(a); return {a[1]/l, a[2]/l, a[3]/l} end
function vlerp(a, b, t) return {a[1]+t*(b[1]-a[1]), a[2]+t*(b[2]-a[2]), a[3]+t*(b[3]-a[3])} end
function angleDeg(a, b)
    local c = dot3(a, b) / (vlen(a) * vlen(b))
    return math.deg(math.acos(math.max(-1, math.min(1, c))))
end
function copyq(q) local r = {}; for i = 1, #q do r[i] = q[i] end; return r end
function qDist(a, b) local s = 0; for i = 1, #a do s = s + (a[i]-b[i])^2 end; return math.sqrt(s) end
function qMaxDelta(a, b) local m = 0; for i = 1, #a do m = math.max(m, math.abs(a[i]-b[i])) end; return m end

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

function setQ(q) for i = 1, 6 do sim.setJointPosition(joints[i], q[i]) end end
function getQ() local q = {}; for i = 1, 6 do q[i] = sim.getJointPosition(joints[i]) end; return q end

function tipState()
    local m = sim.getObjectMatrix(tip, -1)
    local p = {m[4] + m[1]*tLoc[1] + m[2]*tLoc[2] + m[3]*tLoc[3],
               m[8] + m[5]*tLoc[1] + m[6]*tLoc[2] + m[7]*tLoc[3],
               m[12] + m[9]*tLoc[1] + m[10]*tLoc[2] + m[11]*tLoc[3]}
    local d = {m[1]*dLoc[1] + m[2]*dLoc[2] + m[3]*dLoc[3],
               m[5]*dLoc[1] + m[6]*dLoc[2] + m[7]*dLoc[3],
               m[9]*dLoc[1] + m[10]*dLoc[2] + m[11]*dLoc[3]}
    return p, d
end

W_DIR, MAX_STEP = 0.25, 0.2

function jacobianAnalytic(p, d)
    local J = {{}, {}, {}, {}, {}, {}}
    for i = 1, 6 do
        local m = sim.getObjectMatrix(joints[i], -1)
        local z = {m[3], m[7], m[11]}
        local o = {m[4], m[8], m[12]}
        local jp, jd = cross(z, vsub(p, o)), cross(z, d)
        for r = 1, 3 do J[r][i] = jp[r]; J[r+3][i] = W_DIR * jd[r] end
    end
    return J
end

function jacobianNumeric(q, p, d)
    local J = {{}, {}, {}, {}, {}, {}}
    local h = 1e-3
    for i = 1, 6 do
        local q2 = copyq(q); q2[i] = q2[i] + h
        setQ(q2)
        local p2, d2 = tipState()
        for r = 1, 3 do J[r][i] = (p2[r]-p[r]) / h; J[r+3][i] = W_DIR * (d2[r]-d[r]) / h end
    end
    setQ(q)
    return J
end

function solve6(A, b)
    local n = 6
    local M = {}
    for i = 1, n do M[i] = {}; for j = 1, n do M[i][j] = A[i][j] end; M[i][n+1] = b[i] end
    for c = 1, n do
        local piv = c
        for r = c+1, n do if math.abs(M[r][c]) > math.abs(M[piv][c]) then piv = r end end
        M[c], M[piv] = M[piv], M[c]
        local pv = M[c][c]
        if math.abs(pv) < 1e-14 then return nil end
        for r = c+1, n do
            local f = M[r][c] / pv
            for k = c, n+1 do M[r][k] = M[r][k] - f * M[c][k] end
        end
    end
    local x = {}
    for i = n, 1, -1 do
        local s = M[i][n+1]
        for j = i+1, n do s = s - M[i][j] * x[j] end
        x[i] = s / M[i][i]
    end
    return x
end

function ikSolve(qStart, tpos, n, maxIter)
    local q = copyq(qStart)
    local ep, ea = 1e9, 1e9
    for it = 1, maxIter + 1 do
        setQ(q)
        local p, d = tipState()
        local e, ed = vsub(tpos, p), vsub(n, d)
        ep, ea = vlen(e), angleDeg(d, n)
        if ep < POS_TOL * 0.5 and ea < ANG_TOL * 0.5 then return q, true, ep, ea end
        if it > maxIter then break end
        local J = useNumeric and jacobianNumeric(q, p, d) or jacobianAnalytic(p, d)
        local rhs = {e[1], e[2], e[3], W_DIR*ed[1], W_DIR*ed[2], W_DIR*ed[3]}
        local lam = 0.004 + 0.08 * math.min(1, ep + W_DIR * vlen(ed))
        local A = {}
        for i = 1, 6 do
            A[i] = {}
            for j = 1, 6 do
                local s = 0
                for k = 1, 6 do s = s + J[i][k] * J[j][k] end
                A[i][j] = s
            end
            A[i][i] = A[i][i] + lam * lam
        end
        local y = solve6(A, rhs)
        if not y then break end
        local dq, mx = {}, 0
        for k = 1, 6 do
            local s = 0
            for i = 1, 6 do s = s + J[i][k] * y[i] end
            dq[k] = s
            mx = math.max(mx, math.abs(s))
        end
        if mx ~= mx then break end
        local sc = (mx > MAX_STEP) and (MAX_STEP / mx) or 1
        for k = 1, 6 do q[k] = q[k] + dq[k] * sc end
    end
    return q, (ep < POS_TOL and ea < ANG_TOL), ep, ea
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

function clearance()
    local P = {}
    for i = 2, 6 do P[i] = sim.getObjectPosition(joints[i], -1) end
    local tp = tipState()
    local tc = toolObj and sim.getObjectPosition(toolObj, -1) or vscale(vadd(P[6], tp), 0.5)
    local pts = {}
    local function seg(a, b, fr, r, isTip)
        for _, f in ipairs(fr) do pts[#pts + 1] = {vlerp(a, b, f), r, isTip} end
    end
    seg(P[2], P[3], {0.35, 0.7, 1.0}, 0.065)
    seg(P[3], P[4], {0.25, 0.5, 0.75, 1.0}, 0.055)
    seg(P[4], P[5], {0.5, 1.0}, 0.055)
    seg(P[5], P[6], {0.5, 1.0}, 0.050)
    seg(P[6], tc,   {0.0, 0.5}, 0.045)
    seg(P[6], tc,   {1.0}, 0.022)
    seg(tc, tp,     {0.5}, 0.020, true)
    seg(tc, tp,     {1.0}, 0.010, true)

    local minc = 1e9
    CLR_WHY = nil
    for _, pt in ipairs(pts) do
        local p, r, isTip = pt[1], pt[2], pt[3]
        local need = r + SAFETY
        if robotBox then
            local c = boxRoom(robotBox, p, need)
            if c < minc then minc, CLR_WHY = c, 'the UR5 table' end
        end
        if tankBox then
            local c = boxRoom(tankBox, p, need)
            if c < minc then minc, CLR_WHY = c, 'the tank table' end
        end
        if not isTip and p[3] > cylBottom - need and p[3] < cylTop + need then
            local dx, dy = p[1] - cylC[1], p[2] - cylC[2]
            local c = math.sqrt(dx*dx + dy*dy) - CYL_RADIUS - need
            if c < minc then minc, CLR_WHY = c, 'the tank wall' end
        end
    end
    return minc
end

function jointBlend(qa, qb, count)
    local samples, minc = {}, 1e9
    for k = 0, count do
        local q = {}
        for i = 1, 6 do q[i] = qa[i] + (qb[i] - qa[i]) * k / count end
        setQ(q)
        minc = math.min(minc, clearance())
        samples[#samples + 1] = q
    end
    return samples, minc
end

function advance(qFrom, fromP, toP, nsub)
    local samples, q = {copyq(qFrom)}, qFrom
    local worstP, worstA, minc = 0, 0, 1e9
    for s = 1, nsub do
        local f = s / nsub
        local q2, ok, ep, ea = ikSolve(q, vlerp(fromP.pos, toP.pos, f), vunit(vlerp(fromP.n, toP.n, f)), 60)
        if not ok then return nil, 'unreachable' end
        local c = clearance()
        if c < 0 then return nil, 'collision' end
        minc = math.min(minc, c)
        worstP, worstA = math.max(worstP, ep), math.max(worstA, ea)
        samples[#samples + 1] = q2
        q = q2
    end
    return samples, 'ok', worstP, worstA, minc
end

function multiStart(tpos, n, centre, spread, tries, wanted, ref, iters)
    local best, bestCost, found, sawHit = nil, 1e9, 0, false
    for k = 1, tries do
        local seed = {}
        for i = 1, 6 do
            if centre then seed[i] = centre[i] + (math.random() * 2 - 1) * spread
            else seed[i] = (math.random() * 2 - 1) * math.pi end
        end
        seed[6] = homeQ[6]
        local q, ok = ikSolve(seed, tpos, n, iters)
        if ok then
            if clearance() < 0 then
                sawHit = true
            else
                local cost = qDist(q, ref)
                if cost < bestCost then best, bestCost = q, cost end
                found = found + 1
                if found >= wanted then break end
            end
        end
    end
    return best, sawHit
end

function collectCandidates(tpos, n, maxCands, tries)
    local cands = {}
    for k = 1, tries do
        local seed = {}
        for i = 1, 6 do seed[i] = (math.random() * 2 - 1) * math.pi end
        seed[6] = homeQ[6]
        local q, ok = ikSolve(seed, tpos, n, 80)
        if ok and clearance() >= 0 then
            local dup = false
            for _, c in ipairs(cands) do if qDist(c, q) < 0.6 then dup = true; break end end
            if not dup then
                local _, bc = jointBlend(homeQ, q, 24)
                if bc >= 0 then
                    cands[#cands + 1] = q
                    if #cands >= maxCands then break end
                end
            end
        end
    end
    table.sort(cands, function(a, b) return qDist(a, homeQ) < qDist(b, homeQ) end)
    return cands
end

function outPose(P) return {pos = vadd(P.pos, vscale(P.n, -APPROACH_DIST)), n = P.n} end

function traverse(qA, ap, recover)
    local R = {segs = {}, status = {}, reached = 0, worstP = 0, worstA = 0, worstWall = 0, minClear = 1e9, switches = 0}
    local segs = R.segs
    segs[#segs + 1] = {samples = (jointBlend(homeQ, qA, 40)), steps = TRANSIT_STEPS, eased = true}
    local lastQ, lastP, firstKept, skipped = qA, ap, true, 0

    for idx, P in ipairs(POSES) do
        local nsub = (firstKept and 20 or 12) * (skipped + 1)
        local samples, why, wp, wa, mc = advance(lastQ, lastP, P, nsub)
        local steps = firstKept and TRANSIT_STEPS or SCAN_STEPS * (skipped + 1)
        local eased = firstKept
        if not samples and recover then
            local hit = false
            for stage = 1, 2 do
                local q2, h
                if stage == 1 then q2, h = multiStart(P.pos, P.n, lastQ, 0.8, 25, 3, lastQ, 50)
                else               q2, h = multiStart(P.pos, P.n, nil, 0, 40, 3, lastQ, 60) end
                hit = hit or h
                if q2 and qMaxDelta(q2, lastQ) < (stage == 1 and 1.2 or 4.5) then
                    local bs, bc = jointBlend(lastQ, q2, stage == 1 and 30 or 60)
                    if bc >= 0 then
                        setQ(q2)
                        local p, d = tipState()
                        samples, why, wp, wa, mc = bs, 'ok', vlen(vsub(P.pos, p)), angleDeg(d, P.n), bc
                        if stage == 2 then steps, eased = TRANSIT_STEPS, true; R.switches = R.switches + 1 end
                        break
                    end
                end
            end
            if not samples then why = (why == 'collision' or hit) and 'collision' or 'unreachable' end
        end
        if samples then
            segs[#segs + 1] = {samples = samples, steps = steps, eased = eased}
            lastQ, lastP, firstKept, skipped = samples[#samples], P, false, 0
            R.status[idx] = 'o'
            R.reached = R.reached + 1
            R.minClear = math.min(R.minClear, mc)
            R.worstP, R.worstA = math.max(R.worstP, wp), math.max(R.worstA, wa)
            setQ(lastQ)
            local tpos = tipState()
            R.worstWall = math.max(R.worstWall, math.abs(math.sqrt((tpos[1]-cylC[1])^2 + (tpos[2]-cylC[2])^2) - CYL_RADIUS - STANDOFF))
        else
            R.status[idx] = (why == 'collision') and 'c' or 'x'
            skipped = skipped + 1
            setQ(lastQ)
        end
    end

    local rs = advance(lastQ, lastP, outPose(lastP), 20)
    if rs then
        segs[#segs + 1] = {samples = rs, steps = TRANSIT_STEPS, eased = true}
        lastQ = rs[#rs]
    end
    local hs, hc = jointBlend(lastQ, homeQ, 40)
    if hc < 0 then
        local s1, c1 = jointBlend(lastQ, qA, 30)
        local s2, c2 = jointBlend(qA, homeQ, 40)
        if c1 >= 0 and c2 >= 0 then
            segs[#segs + 1] = {samples = s1, steps = TRANSIT_STEPS, eased = true}
            hs, hc = s2, c2
        end
    end
    segs[#segs + 1] = {samples = hs, steps = TRANSIT_STEPS, eased = true}
    R.minClear = math.min(R.minClear, hc)
    R.homeClear = hc
    return R
end

local function mv(m, u)
    return {m[1]*u[1] + m[2]*u[2] + m[3]*u[3], m[5]*u[1] + m[6]*u[2] + m[7]*u[3], m[9]*u[1] + m[10]*u[2] + m[11]*u[3]}
end
local function rot(v, axis, ang)
    local c, s, k = math.cos(ang), math.sin(ang), dot3(axis, v)
    local x = cross(axis, v)
    return {v[1]*c + x[1]*s + axis[1]*k*(1-c), v[2]*c + x[2]*s + axis[2]*k*(1-c), v[3]*c + x[3]*s + axis[3]*k*(1-c)}
end
local function frameState()
    local p, d = tipState()
    local w = mv(sim.getObjectMatrix(tip, -1), wLoc)
    return p, {d, w, cross(d, w)}
end
local function oriErr(cur, tgt)
    local e, tr = {0, 0, 0}, 0
    for k = 1, 3 do
        local x = cross(cur[k], tgt[k])
        for r = 1, 3 do e[r] = e[r] + 0.5 * x[r] end
        tr = tr + dot3(cur[k], tgt[k])
    end
    return e, (tr - 1) / 2
end
local function jacobian6(q, scale)
    local p, f = frameState()
    local J = {{}, {}, {}, {}, {}, {}}
    for i = 1, 6 do
        local lin, ang
        if useNumeric then
            local h, q2 = 1e-4, copyq(q); q2[i] = q2[i] + h
            setQ(q2)
            local p2, f2 = frameState()
            lin, ang = vscale(vsub(p2, p), 1/h), vscale(oriErr(f, f2), 1/h)
            setQ(q)
        else
            local m = sim.getObjectMatrix(joints[i], -1)
            local z, o = {m[3], m[7], m[11]}, {m[4], m[8], m[12]}
            lin, ang = cross(z, vsub(p, o)), z
        end
        for r = 1, 3 do J[r][i] = lin[r]; J[r+3][i] = scale * ang[r] end
    end
    return J
end
local function ik6(qStart, tpos, tgt)
    local q, ep = copyq(qStart), 1e9
    for it = 1, CAP_ITER do
        setQ(q)
        local p, f = frameState()
        local e = vsub(tpos, p)
        local eo, c = oriErr(f, tgt)
        ep = vlen(e)
        local ea = vlen(eo)
        if ep < POS_TOL * 0.5 and ea < math.rad(ANG_TOL) * 0.5 then
            if c > 0 then
                for i = 1, 6 do q[i] = (q[i] + math.pi) % (2 * math.pi) - math.pi end
                setQ(q)
                return q, true, ep
            end
            eo, ea = vscale(f[1], 0.3), 0.3
        end
        local J = jacobian6(q, W_DIR)
        local rhs = {e[1], e[2], e[3], W_DIR*eo[1], W_DIR*eo[2], W_DIR*eo[3]}
        local lam = 0.004 + 0.08 * math.min(1, ep + W_DIR * ea)
        local A = {}
        for i = 1, 6 do
            A[i] = {}
            for j = 1, 6 do
                local s = 0
                for k = 1, 6 do s = s + J[i][k] * J[j][k] end
                A[i][j] = s
            end
            A[i][i] = A[i][i] + lam * lam
        end
        local y = solve6(A, rhs)
        if not y then break end
        local dq, mx = {}, 0
        for k = 1, 6 do
            local s = 0
            for i = 1, 6 do s = s + J[i][k] * y[i] end
            dq[k] = s; mx = math.max(mx, math.abs(s))
        end
        if mx ~= mx then break end
        local sc = (mx > 0.25) and (0.25 / mx) or 1
        for k = 1, 6 do q[k] = q[k] + dq[k] * sc end
    end
    return q, false, ep
end
local function eigMinMax(A)
    for sweep = 1, 40 do
        for p = 1, 5 do for q = p + 1, 6 do
            if math.abs(A[p][q]) > 1e-15 then
                local th = (A[q][q] - A[p][p]) / (2 * A[p][q])
                local t = ((th >= 0) and 1 or -1) / (math.abs(th) + math.sqrt(th*th + 1))
                local c = 1 / math.sqrt(t*t + 1); local s = t * c
                for k = 1, 6 do local a, b = A[k][p], A[k][q]; A[k][p], A[k][q] = c*a - s*b, s*a + c*b end
                for k = 1, 6 do local a, b = A[p][k], A[q][k]; A[p][k], A[q][k] = c*a - s*b, s*a + c*b end
            end
        end end
    end
    local prod, mn = 1, 1e9
    for i = 1, 6 do local l = math.max(A[i][i], 0); prod = prod * l; mn = math.min(mn, l) end
    return math.sqrt(prod), math.sqrt(mn)
end
local function measures(q)
    setQ(q)
    local J = jacobian6(q, 1)
    local A = {}
    for i = 1, 6 do
        A[i] = {}
        for j = 1, 6 do local s = 0; for k = 1, 6 do s = s + J[i][k] * J[j][k] end; A[i][j] = s end
    end
    local w, smin = eigMinMax(A)
    local margin = 1e9
    for i = 1, 6 do margin = math.min(margin, math.min(q[i] + 2*math.pi, 2*math.pi - q[i]) / (4*math.pi)) end
    return w, smin, margin
end
local function randomQ()
    local s = {}
    for i = 1, 6 do s[i] = (math.random() * 2 - 1) * math.pi end
    return s
end

local function nominal(P, tgt)
    local sols, conv, tried, best, bestW, hit, bestPe = {}, 0, 0, nil, -1, false, 1e9
    for k = 1, CAP_NOMINAL_SEEDS do
        local q, ok, ep = ik6(k == 1 and homeQ or randomQ(), P.pos, tgt)
        tried, bestPe = k, math.min(bestPe, ep)
        if ok then
            conv = conv + 1
            if clearance() < 0 then hit = true
            else
                local new = true
                for _, s in ipairs(sols) do
                    local far = false
                    for i = 1, 6 do if math.abs((q[i] - s[i] + math.pi) % (2*math.pi) - math.pi) >= 0.5 then far = true end end
                    if not far then new = false; break end
                end
                if new then
                    sols[#sols + 1] = q
                    local w = measures(q)
                    if w > bestW then best, bestW = q, w end
                end
            end
        end
        if k >= 8 and conv == 0 and bestPe > 0.03 then break end
    end
    local R = {status = best and 'reachable' or (hit and 'collision' or 'unreachable'), q = best,
               nsol = #sols, succ = conv / tried, w = 0, smin = 0, margin = 0}
    if best then R.w, R.smin, R.margin = measures(best) end
    return R
end

function capabilityMap()
    local m = sim.getObjectMatrix(tip, -1)
    local d = mv(m, dLoc)
    local ref
    if toolObj then
        local mo, bb = sim.getObjectMatrix(toolObj, -1), readBBox(toolObj)
        local axes = {{mo[1], mo[5], mo[9]}, {mo[2], mo[6], mo[10]}, {mo[3], mo[7], mo[11]}}
        local dims = bb and {bb[2]-bb[1], bb[4]-bb[3], bb[6]-bb[5]} or {0, 0, 0}
        local best = -1
        for k = 1, 3 do
            if math.abs(dot3(vunit(axes[k]), d)) < 0.7 and dims[k] > best + 1e-6 then ref, best = vunit(axes[k]), dims[k] end
        end
    end
    ref = ref or ((math.abs(d[3]) < 0.9) and {0, 0, 1} or {1, 0, 0})
    ref = vunit(vsub(ref, vscale(d, dot3(ref, d))))
    wLoc = {m[1]*ref[1] + m[5]*ref[2] + m[9]*ref[3], m[2]*ref[1] + m[6]*ref[2] + m[10]*ref[3], m[3]*ref[1] + m[7]*ref[2] + m[11]*ref[3]}

    local rb = sim.getObjectPosition(joints[1], -1)
    local a0 = atan2(rb[2] - cylC[2], rb[1] - cylC[1])
    local tankTop = tankBox and tankBox.topZ or cylBottom
    local zLow, zHigh = math.max(cylBottom + END_MARGIN, tankTop + CAP_ROW_ABOVE_TABLE), cylTop - END_MARGIN
    local step = (CAP_ARC_DEG >= 360) and CAP_ARC_DEG / CAP_N_ANGLE or CAP_ARC_DEG / math.max(CAP_N_ANGLE - 1, 1)
    local total = CAP_N_ANGLE * CAP_N_HEIGHT
    print(string.format("Capability map: %d positions x 60 orientations. This takes several minutes ...", total))

    local list, last = {}, nil
    for j = 0, CAP_N_HEIGHT - 1 do
        local z = zLow + (zHigh - zLow) * j / math.max(CAP_N_HEIGHT - 1, 1)
        for kk = 0, CAP_N_ANGLE - 1 do
            local th = -CAP_ARC_DEG / 2 + kk * step
            local c, s = math.cos(a0 + math.rad(th)), math.sin(a0 + math.rad(th))
            local rad = CYL_RADIUS + STANDOFF
            local n, up = {-c, -s, 0}, {0, 0, 1}
            local P = {pos = {cylC[1] + rad*c, cylC[2] + rad*s, z}, row = j + 1, col = kk + 1, theta = th}
            local side = cross(n, up)
            local R = nominal(P, {n, up, cross(n, up)})
            local dirs = {{n, up}}
            local t = math.rad(CAP_TILT_DEG)
            for _, ax in ipairs({up, side}) do
                for _, sg in ipairs({1, -1}) do dirs[#dirs + 1] = {rot(n, ax, sg*t), rot(up, ax, sg*t)} end
            end
            local hits, hitsN, found = 0, 0, R.q
            for a, F in ipairs(dirs) do
                local prev = nil
                for r = 0, 11 do
                    local sol = nil
                    if a == 1 and r == 0 then sol = R.q
                    else
                        local w = rot(F[2], F[1], r * math.pi / 6)
                        local tgt = {F[1], w, cross(F[1], w)}
                        local warm = {}
                        for _, x in ipairs({prev or false, R.q or false, found or false, last or false}) do if x then warm[#warm+1] = x end end
                        local conv, bestPe = 0, 1e9
                        for k = 1, CAP_SEEDS do
                            local q, ok, ep = ik6(warm[k] or randomQ(), P.pos, tgt)
                            bestPe = math.min(bestPe, ep)
                            if ok then
                                conv = conv + 1
                                if clearance() >= 0 then sol = q; break end
                            end
                            if k >= 6 and conv == 0 and bestPe > 0.03 then break end
                        end
                    end
                    if sol then
                        prev, found = sol, sol
                        hits = hits + 1
                        if a == 1 then hitsN = hitsN + 1 end
                    end
                end
            end
            last = found or last
            R.ri, R.riNormal, R.P = hits / 60, hitsN / 12, P
            list[#list + 1] = R
        end
        print(string.format("  capability map: %d of %d positions done", #list, total))
        setQ(homeQ)
    end

    local sum, sumN, nr, rescued = 0, 0, 0, 0
    for _, R in ipairs(list) do
        sum, sumN = sum + R.ri, sumN + R.riNormal
        if R.status == 'reachable' then nr = nr + 1 elseif R.ri > 0 then rescued = rescued + 1 end
    end
    print("Reachability index R_i in % (top row first):")
    for j = CAP_N_HEIGHT, 1, -1 do
        local line = {}
        for k = 1, CAP_N_ANGLE do line[k] = string.format('%3.0f', 100 * list[(j-1)*CAP_N_ANGLE + k].ri) end
        print(string.format("  row %d: %s", j, table.concat(line, ' ')))
    end
    print(string.format("SUMMARY_CAPABILITY,ur5,reachable nominal %d of %d,mean R_i %.1f%%,normal only %.1f%%,rescued %d",
          nr, total, 100*sum/total, 100*sumN/total, rescued))

    local dir = ''
    local okd, sp = pcall(sim.getStringParameter, sim.stringparam_scene_path)
    if okd and type(sp) == 'string' and sp ~= '' then dir = sp .. '/' end
    local f = io.open(dir .. 'capability_ur5.csv', 'w')
    if not f then print("NOTE: could not write capability_ur5.csv (save the scene once)."); return end
    f:write('pose,row,col,theta_deg,x,y,z,status,reachable,n_solutions,success_rate,manipulability,sigma_min,limit_margin,reach_index,reach_index_normal\n')
    for i, R in ipairs(list) do
        local P = R.P
        f:write(string.format('%d,%d,%d,%.1f,%.4f,%.4f,%.4f,%s,%d,%d,%.3f,%.5f,%.5f,%.4f,%.4f,%.4f\n', i, P.row, P.col, P.theta,
                P.pos[1], P.pos[2], P.pos[3], R.status, R.status == 'reachable' and 1 or 0, R.nsol, R.succ, R.w, R.smin, R.margin, R.ri, R.riNormal))
    end
    f:close()
    print("Capability table written to: " .. dir .. 'capability_ur5.csv')
end

function sysCall_init()
    math.randomseed(12345)
    local cyl   = sim.getObjectHandle(CYL_NAME)
    local robot = sim.getObjectHandle(ROBOT_NAME)
    tip         = sim.getObjectHandle(TIP_NAME)
    local ok, h = pcall(sim.getObjectHandle, TOOL_NAME)
    toolObj = (ok and h ~= -1) and h or nil
    ok, h = pcall(sim.getObjectHandle, TARGET_NAME)
    targetObj = (ok and h ~= -1) and h or nil

    joints = {}
    for i = 1, 6 do
        joints[i] = sim.getObjectHandle('UR5_joint' .. i)
        sim.setJointMode(joints[i], sim.jointmode_ik, 0)
    end
    homeQ = getQ()
    done = false

    local mt = sim.getObjectMatrix(tip, -1)
    local tp = {mt[4], mt[8], mt[12]}
    local function toTipFrame(u)
        return {mt[1]*u[1] + mt[5]*u[2] + mt[9]*u[3],
                mt[2]*u[1] + mt[6]*u[2] + mt[10]*u[3],
                mt[3]*u[1] + mt[7]*u[2] + mt[11]*u[3]}
    end
    dLoc, tLoc = {0, 0, 1}, {0, 0, 0}
    if toolObj then
        local mo = sim.getObjectMatrix(toolObj, -1)
        local centre = {mo[4], mo[8], mo[12]}
        local v = vsub(tp, centre)
        local L = vlen(v)
        if L > 0.01 then
            local u = vscale(v, 1 / L)
            dLoc = toTipFrame(u)
            local ul = {mo[1]*u[1] + mo[5]*u[2] + mo[9]*u[3],
                        mo[2]*u[1] + mo[6]*u[2] + mo[10]*u[3],
                        mo[3]*u[1] + mo[7]*u[2] + mo[11]*u[3]}
            local best = math.max(math.abs(ul[1]), math.abs(ul[2]), math.abs(ul[3]))
            print(string.format("Probe: %.0f mm long (middle of '%s' to '%s'), pointing along the probe axis (alignment %.3f).",
                  L * 2000, TOOL_NAME, TIP_NAME, best))
            if best < 0.99 then
                print("WARNING: '" .. TIP_NAME .. "' is not on the probe's long axis. Place it at the centre of the probe's far end face, otherwise 'perpendicular' is measured along the wrong line.")
            end
        else
            local bb = readBBox(toolObj)
            local axes = {{mo[1], mo[5], mo[9]}, {mo[2], mo[6], mo[10]}, {mo[3], mo[7], mo[11]}}
            local dims = bb and {bb[2] - bb[1], bb[4] - bb[3], bb[6] - bb[5]} or {PROBE_LENGTH, 0, 0}
            local k = 1
            for i = 2, 3 do if dims[i] > dims[k] then k = i end end
            local u = vunit(axes[k])
            local j6 = sim.getObjectPosition(joints[6], -1)
            if dot3(u, vsub(centre, j6)) < 0 then u = vscale(u, -1) end
            local half = dims[k] / 2
            if not bb then
                print(string.format("NOTE: could not read the size of '%s'; assuming a probe length of %.0f mm along the x axis.", TOOL_NAME, PROBE_LENGTH * 1000))
            end
            dLoc = toTipFrame(u)
            tLoc = toTipFrame(vscale(u, half))
            print(string.format("NOTE: '%s' is in the middle of '%s'. Using the far end of the probe (%.0f mm further out) as the tip, so nothing needs moving.",
                  TIP_NAME, TOOL_NAME, half * 1000))
        end
    else
        print("NOTE: no '" .. TOOL_NAME .. "' object; using the z axis of '" .. TIP_NAME .. "' as probe direction.")
    end

    useNumeric = false
    do
        local worst = 0
        for trial = 1, 2 do
            local q = copyq(homeQ)
            if trial == 2 then for i = 1, 6 do q[i] = q[i] + 0.4 * math.sin(i * 1.7) end end
            setQ(q)
            local p, d = tipState()
            local Ja, Jn = jacobianAnalytic(p, d), jacobianNumeric(q, p, d)
            local mx, df = 1e-9, 0
            for r = 1, 6 do for c = 1, 6 do
                mx = math.max(mx, math.abs(Jn[r][c])); df = math.max(df, math.abs(Ja[r][c] - Jn[r][c]))
            end end
            worst = math.max(worst, df / mx)
        end
        setQ(homeQ)
        if worst > 0.03 then
            useNumeric = true
            print(string.format("NOTE: joint frames did not match the analytic Jacobian (%.0f %%); using finite differences (slower).", worst * 100))
        end
    end

    cylC = sim.getObjectPosition(cyl, -1)
    local rb = sim.getObjectPosition(robot, -1)
    local cb = readBBox(cyl)
    if cb then
        local r = math.max(cb[2] - cb[1], cb[4] - cb[3]) / 2
        local hgt = cb[6] - cb[5]
        if math.abs(r - CYL_RADIUS) > 0.005 or math.abs(hgt - CYL_HEIGHT) > 0.005 then
            print(string.format("NOTE: '%s' is %.0f mm in diameter and %.0f mm long in the scene; using that instead of the settings.",
                  CYL_NAME, r * 2000, hgt * 1000))
        end
        CYL_RADIUS, CYL_HEIGHT = r, hgt
    end
    cylBottom, cylTop = cylC[3] - CYL_HEIGHT / 2, cylC[3] + CYL_HEIGHT / 2
    robotBox = makeBox(ROBOT_TABLE_NAME, rb[3], nil)
    tankBox  = makeBox(TANK_TABLE_NAME, cylBottom, TANK_TABLE_FOOTPRINT)
    local tankTop = tankBox and tankBox.topZ or cylBottom
    print(string.format("Water tank: radius %.0f mm, from z = %.3f to %.3f m, %.2f m from the robot base axis.",
          CYL_RADIUS * 1000, cylBottom, cylTop, math.sqrt((rb[1]-cylC[1])^2 + (rb[2]-cylC[2])^2)))
    local tankDist = math.sqrt((rb[1]-cylC[1])^2 + (rb[2]-cylC[2])^2)
    if tankDist > MAX_TANK_DIST then
        print(string.format('ERROR: the tank is %.2f m from the robot base axis. The UR5 reaches 0.85 m, and a probe held horizontally against', tankDist))
        print(string.format('the wall needs the tank within about %.2f m (best 0.5 - 0.7 m). Move Tank_Table and Water_Tank towards the robot and press Play again.', MAX_TANK_DIST))
        stopNext = true
        return
    end

    local zLow  = math.max(cylBottom + END_MARGIN, tankTop + MIN_ROW_ABOVE_TABLE)
    local zHigh = cylTop - END_MARGIN
    local a0 = atan2(rb[2] - cylC[2], rb[1] - cylC[1])
    POSES = {}
    local grp = sim.createDummy(0.01)
    sim.setObjectName(grp, 'TCP_targets')
    for j = 0, N_HEIGHT - 1 do
        local z = zLow + (zHigh - zLow) * j / math.max(N_HEIGHT - 1, 1)
        for k = 0, N_ANGLE - 1 do
            local i = (j % 2 == 0) and k or (N_ANGLE - 1 - k)
            local a = a0 + math.rad(-ARC_DEG / 2) + math.rad(ARC_DEG) * i / math.max(N_ANGLE - 1, 1)
            local c, s = math.cos(a), math.sin(a)
            local r = CYL_RADIUS + STANDOFF
            local P = {pos = {cylC[1] + r * c, cylC[2] + r * s, z}, n = {-c, -s, 0}, row = j + 1, col = i + 1}
            local dm = sim.createDummy(0.02)
            sim.setObjectPosition(dm, -1, P.pos)
            sim.setObjectQuaternion(dm, -1, quatFromAxes({0, 0, 1}, cross(P.n, {0, 0, 1}), P.n))
            sim.setObjectName(dm, string.format('target_%d_%d', j, i))
            sim.setObjectParent(dm, grp, true)
            POSES[#POSES + 1] = P
        end
    end
    print(string.format("Scan rows from z = %.3f to %.3f m (%d poses).", zLow, zHigh, #POSES))

    if CAPABILITY_MAP then
        capabilityMap()
        setQ(homeQ)
        math.randomseed(12345)
    end

    print('Planning (solving inverse kinematics, checking collisions) ...')
    local ap = outPose(POSES[1])
    local cands = collectCandidates(ap.pos, ap.n, 6, 150)
    if #cands == 0 then
        local reach, hits, why = 0, 0, {}
        for k = 1, 150 do
            local seed = {}
            for i = 1, 6 do seed[i] = (math.random() * 2 - 1) * math.pi end
            seed[6] = homeQ[6]
            local q, ok = ikSolve(seed, ap.pos, ap.n, 80)
            if ok then
                reach = reach + 1
                if clearance() < 0 then hits = hits + 1; why[CLR_WHY or '?'] = (why[CLR_WHY or '?'] or 0) + 1 end
            end
        end
        local rb = sim.getObjectPosition(robot, -1)
        print(string.format('ERROR: no usable arm configuration for the approach point (%.0f mm in front of the first scan pose).', APPROACH_DIST * 1000))
        print(string.format('  tank axis is %.3f m from the robot base axis; approach point at height %.3f m (robot base z = %.3f m).',
              math.sqrt((cylC[1]-rb[1])^2 + (cylC[2]-rb[2])^2), ap.pos[3], rb[3]))
        print(string.format('  inverse kinematics found %d reachable solutions out of 150 tries; %d of them hit something.', reach, hits))
        for name, n in pairs(why) do print(string.format('  %d solutions collide with %s', n, name)) end
        if reach == 0 then
            print('  -> the point is out of the UR5\'s reach, or the probe direction was detected wrongly (check the "Probe:" line above).')
            print('     Move the tank to about 0.5 - 0.7 m from the robot base axis.')
        else
            print('  -> the arm can get there, but only through a table or the tank. Check the table sizes/heights printed above,')
            print('     and that the tank table does not overlap the robot or its table.')
        end
        setQ(homeQ)
        stopNext = true
        return
    end

    local bestQ, bestReached = cands[1], -1
    for k, q in ipairs(cands) do
        local R = traverse(q, ap, false)
        if R.reached > bestReached then bestQ, bestReached = q, R.reached end
        if R.reached == #POSES then break end
    end
    local R = traverse(bestQ, ap, true)

    local grid = {}
    for j = 1, N_HEIGHT do grid[j] = {} end
    for idx, P in ipairs(POSES) do grid[P.row][P.col] = R.status[idx] end
    print(string.format('Compared %d arm configurations; best one covers %d of %d poses.', #cands, bestReached, #POSES))
    print('Pose map (bottom row first, left to right along the arc):  o reached   x out of reach   c would collide')
    for j = 1, N_HEIGHT do print('  row ' .. j .. ':  ' .. table.concat(grid[j], ' ')) end
    print(string.format('Reached %d of %d poses.', R.reached, #POSES))
    if R.reached > 0 then
        print(string.format('Reached poses: probe within %.2f deg of perpendicular, tip within %.2f mm of its target, wall distance off by at most %.2f mm.',
              R.worstA, R.worstP * 1000, R.worstWall * 1000))
        print(string.format('Smallest clearance to the tables and tank on the whole path: %.0f mm (must stay above 0).', R.minClear * 1000))
    end
    if R.switches > 0 then
        print(string.format('The arm changes configuration %d time(s) during the scan (collision-checked joint-space move).', R.switches))
    end
    if R.homeClear < 0 then
        print(string.format('WARNING: the way back home passes %.0f mm inside the clearance limit.', -R.homeClear * 1000))
    end
    if R.reached < #POSES then
        print('Skipped poses cannot be reached exactly perpendicular without a collision. Moving the tank closer to the robot, ' ..
              'narrowing ARC_DEG, or fewer rows usually fixes it.')
    end

    setQ(homeQ)
    SEG_LIST = R.segs
    segIdx, t, hold = 1, 0, 0
end

function sysCall_actuation()
    if stopNext then
        stopNext = false
        done = true
        sim.stopSimulation()
        return
    end
    if done then return end

    if segIdx > #SEG_LIST then
        hold = hold + 1
        if hold >= HOLD_STEPS then
            done = true
            print('Finished scan.')
            sim.stopSimulation()
        end
        return
    end

    local seg = SEG_LIST[segIdx]
    t = math.min(t + 1 / seg.steps, 1)
    local e = t
    if seg.eased then e = t * t * (3 - 2 * t) end

    local N = #seg.samples - 1
    local f = e * N
    local i0 = math.min(math.floor(f), N - 1)
    local frac = f - i0
    local qa, qb = seg.samples[i0 + 1], seg.samples[i0 + 2]
    local q = {}
    for i = 1, 6 do q[i] = qa[i] + frac * (qb[i] - qa[i]) end
    setQ(q)

    if targetObj then
        sim.setObjectPosition(targetObj, -1, sim.getObjectPosition(tip, -1))
        sim.setObjectQuaternion(targetObj, -1, sim.getObjectQuaternion(tip, -1))
    end

    if t >= 1 then
        segIdx = segIdx + 1
        t = 0
    end
end

function sysCall_cleanup()
end
