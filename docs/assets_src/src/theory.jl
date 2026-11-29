# =============================================================================
#  theory.jl — sketches that accompany a derivation rather than a morphology.
#  Docs: theory/ (residues and their derivative; the contours, circles and
#  cuts of holomorphic_functions.md; the contours of kramers_kronig.md; the
#  oscillator of harmonic_oscillator.md).
# =============================================================================

"A pole of order 1 (a disk) or of order 2 (a disk in a ring), at `p`."
function pole_marker(p::Point, order::Int; color = BLUE, r = 4.0)
    if order == 1
        disk(p, r; fill = color, stroke = nothing)
    else
        disk(p, r; fill = color, stroke = nothing)
        disk(p, 2r; fill = nothing, stroke = color, lw = 1.8)
    end
    return nothing
end

"A closed circle of center `c` and radius `r`, run counterclockwise (as the plane is read), with its arrow head at the top."
function contour_circle(c::Point, r; color = VECTOR)
    @layer begin
        setcolor(color)
        setline(1.8)
        circle(c, r, :stroke)
        # at the top of the circle the counterclockwise direction points left
        tip = c + Point(-3, -r)
        d, n = Point(-1, 0), Point(0, 1)
        poly([tip + 4 * d, tip - 5 * d + 4.5 * n, tip - 5 * d - 4.5 * n], :fill; close = true)
    end
    return nothing
end

"The complex plane of one panel, its poles drawn at the given order."
function pole_panel(x0, title, order::Int)
    axis_y = 150.0
    mirror(p) = Point(p.x, 2axis_y - p.y)
    group = [Point(x0 + 140, 78), Point(x0 + 158, 90), Point(x0 + 142, 102)]
    gc, gr = Point(x0 + 147, 90), 34.0
    lone, lr = Point(x0 + 238, 108), 16.0
    label(title, Point(x0 + 150, 18); size = 14)
    @layer (setcolor(GUIDE); setline(1.4); line(Point(x0 + 8, axis_y), Point(x0 + 292, axis_y), :stroke))
    label(m("RR"), Point(x0 + 284, axis_y + 12); size = 13, color = MUTED, halign = :right)
    # conjugates, faded
    pc = order == 1 ? BLUE : PURPLE
    foreach(p -> pole_marker(mirror(p), order; color = tint(pc, 0.7)), [group; lone])
    contour_circle(gc, gr)
    contour_circle(lone, lr)
    foreach(p -> pole_marker(p, order; color = pc), [group; lone])
    label(m("Gamma"), gc + Point(gr * 0.78 + 6, -gr * 0.78 - 4); size = 15, color = VECTOR)
    return nothing
end

"The poles of the residue of a value and of its derivative: the same, one order higher."
function theory_residue_poles(; path = "theory/residue_derivative_poles", panel::Bool = true)
    return sheet(path, 640, 290; panel = panel) do
        pole_panel(10, "value: residues of " * m("N slash Q_0"), 1)
        pole_panel(330, "derivative: residues of " * m("-N delta Q slash Q_0^2"), 2)
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(320, 12), Point(320, 250), :stroke))
        pole_marker(Point(210, 272), 1)
        label(txt("pole of order 1"), Point(222, 272); size = 12, color = MUTED, halign = :left)
        pole_marker(Point(390, 272), 2; color = PURPLE)
        label(txt("pole of order 2"), Point(406, 272); size = 12, color = MUTED, halign = :left)
    end
end

"""
The Gaussian approximation of a planar crack: the nodes of a square grid over a
contour with a contact island, the nodes kept, those whose cell is cut by an
edge, and the footprint of one Gaussian (left); the edge rule on a line of
nodes (right). Docs: theory/gaussian_cracks.md.
"""
function theory_gaussian_crack(; path = "theory/gaussian_crack_grid", panel::Bool = true)
    return sheet(path, 720, 330; panel = panel) do
        # ── the grid over the contour ──
        c = Point(180, 165)
        a, b, θ = 135.0, 95.0, -0.25            # the contour: an ellipse
        island, ri = c + Point(38, -12), 30.0    # and a bonded island
        inside(p) = begin
            q = p - c
            x, y = q.x * cos(θ) + q.y * sin(θ), -q.x * sin(θ) + q.y * cos(θ)
            (x / a)^2 + (y / b)^2 ≤ 1 && distance(p, island) > ri
        end
        ell(c, a, b, θ; fill = tint(RED, 0.86), stroke = CRACK, lw = 2.0)
        disk(island, ri; fill = tint(SLATE, 0.8), stroke = CRACK, lw = 2.0)
        h = 22.0
        # covered fraction of a cell, on 5 × 5 points
        fraction(p) = count(inside(p + Point((i - 3) * h / 5, (j - 3) * h / 5)) for i in 1:5, j in 1:5) / 25
        for i in -7:7, j in -5:5
            p = c + Point(i * h, j * h)
            f = fraction(p)
            if f == 1
                disk(p, 3.4; fill = BLUE, stroke = nothing)
            elseif f > 0
                disk(p, 3.4; fill = ORANGE, stroke = nothing)
            else
                disk(p, 1.5; fill = GUIDE, stroke = nothing)
            end
        end
        # the footprint of one Gaussian, of radius h √H with H = 2
        g = c + Point(-3h, 1h)
        disk(g, h * sqrt(2); fill = nothing, stroke = VECTOR, lw = 1.4, dash = [4, 3])
        label(m("h sqrt(H)"), g + Point(0, h * sqrt(2) + 14); size = 15, color = VECTOR, bg = tint(RED, 0.86))
        # the step
        s0 = c + Point(-7h, -5h - 16)
        arrow_ab(s0, s0 + Point(h, 0); color = INK, lw = 1.2, head = 5)
        arrow_ab(s0 + Point(h, 0), s0; color = INK, lw = 1.2, head = 5)
        label(m("h"), s0 + Point(h / 2, -12); size = 15)
        label(m("cal(S)"), c + Point(-70, -50); size = 18, color = CRACK)
        label(txt("bonded"), island; size = 11, color = INK)
        # legend
        ly = 312.0
        disk(Point(40, ly), 3.4; fill = BLUE, stroke = nothing)
        label(txt("node inside"), Point(50, ly); size = 12, color = MUTED, halign = :left)
        disk(Point(150, ly), 3.4; fill = ORANGE, stroke = nothing)
        label(txt("cell cut by an edge"), Point(160, ly); size = 12, color = MUTED, halign = :left)
        disk(Point(300, ly), 1.5; fill = GUIDE, stroke = nothing)
        label(txt("outside"), Point(310, ly); size = 12, color = MUTED, halign = :left)

        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(375, 14), Point(375, 316), :stroke))

        # ── the edge rule on a line of nodes ──
        x0, y, H1 = 420.0, 190.0, 52.0
        edge = x0 + 3.62 * H1                    # the edge of the region, inside the fourth cell
        @layer begin
            setcolor(tint(RED, 0.86))
            box(Point(x0 - 14, y - 9), Point(edge, y + 9), :fill)
            setcolor(CRACK)
            setline(2.0)
            line(Point(x0 - 14, y - 9), Point(edge, y - 9), :stroke)
            line(Point(x0 - 14, y + 9), Point(edge, y + 9), :stroke)
            line(Point(edge, y - 9), Point(edge, y + 9), :stroke)
        end
        for k in 0:5
            xc = x0 + k * H1
            @layer (setcolor(GUIDE); setline(1.0); setdash([3, 3]); line(Point(xc, y - 30), Point(xc, y + 30), :stroke))
        end
        for k in 0:4
            xn = x0 + (k + 0.5) * H1
            disk(Point(xn, y), 4.0; fill = k < 3 ? BLUE : k == 3 ? ORANGE : GUIDE, stroke = nothing)
        end
        # the covered fraction of the cut cell
        @layer begin
            setcolor(INK)
            setline(1.1)
            line(Point(x0 + 3H1, y + 44), Point(edge, y + 44), :stroke)
            line(Point(x0 + 3H1, y + 39), Point(x0 + 3H1, y + 49), :stroke)
            line(Point(edge, y + 39), Point(edge, y + 49), :stroke)
        end
        label(m("theta h"), Point((x0 + 3H1 + edge) / 2, y + 58); size = 15)
        # the spring that holds the node of the cut cell
        xs = x0 + 3.5 * H1
        @layer begin
            setcolor(ORANGE)
            setline(1.8)
            zig = [Point(xs + (isodd(k) ? 7 : -7) * (0 < k < 8), y - 12 - 6k) for k in 0:8]
            poly(zig, :stroke)
            line(Point(xs - 12, y - 60), Point(xs + 12, y - 60), :stroke)
        end
        label(m("gamma (1 - theta) / theta"), Point(xs + 16, y - 40); size = 15, color = ORANGE, halign = :left)
        label(txt("crack"), Point(x0 + 1.2 * H1, y - 22); size = 13, color = CRACK)
        label(txt("a spring on the node of the cut cell"), Point(550, 62); size = 13, color = MUTED)
        label(txt("coverage counted on the region eroded by ") * m("c_0 h"), Point(550, 290); size = 13, color = MUTED)
    end
end

"Image of the circle of radius `ρ` by the map of coefficients `ms`, as points around `c` at the scale `s`."
function mapped_circle(c::Point, s, ms, ρ; n = 361)
    ω(ζ) = ζ + sum(m * ζ^(-k) for (k, m) in ms)
    return [(z = ω(ρ * cis(θ)); c + Point(s * real(z), -s * imag(z))) for θ in range(0, 2π; length = n)]
end

"Image of the ray of angle `θ`, from the circle to the radius `ρ`."
function mapped_ray(c::Point, s, ms, θ, ρ; n = 40)
    ω(ζ) = ζ + sum(m * ζ^(-k) for (k, m) in ms)
    return [(z = ω(r * cis(θ)); c + Point(s * real(z), -s * imag(z))) for r in range(1, ρ; length = n)]
end

"One plane of the map: the matrix, the hole of contour the image of the unit circle, and the images of circles and rays."
function map_plane(c::Point, s, ms; ρmax = 1.9)
    @layer begin
        setcolor(MATRIX)
        poly(mapped_circle(c, s, ms, ρmax), :fill; close = true)
        setcolor(PORE)
        poly(mapped_circle(c, s, ms, 1.0), :fill; close = true)
        setcolor(GUIDE)
        setline(0.8)
        foreach(ρ -> poly(mapped_circle(c, s, ms, ρ), :stroke; close = true), (1.3, 1.6))
        foreach(θ -> poly(mapped_ray(c, s, ms, θ, ρmax), :stroke), range(0, 2π; length = 13)[1:12])
        setcolor(INK)
        setline(2.0)
        poly(mapped_circle(c, s, ms, 1.0), :stroke; close = true)
    end
    return nothing
end

"The conformal map of the outside of the unit disk onto the outside of a hole, and four holes it gives."
function theory_conformal_map(; path = "theory/conformal_map", panel::Bool = true)
    square = [(3, 1 / 6), (7, 1 / 56), (11, 1 / 176)]
    return sheet(path, 720, 400; panel = panel) do
        map_plane(Point(170, 135), 62, [(1, 0.0)])
        map_plane(Point(540, 135), 62, square)
        label(m("zeta"), Point(170, 135); size = 17)
        label(m("abs(zeta) = 1"), Point(170, 62); size = 13, bg = MATRIX)
        label(txt("hole"), Point(540, 135); size = 12, color = MUTED)
        label(txt("matrix"), Point(540, 30); size = 12, color = MUTED, bg = MATRIX)
        label(m("z = x_2 + upright(i) x_3"), Point(650, 250); size = 13, color = MUTED)
        arrow_ab(Point(300, 135), Point(410, 135); color = VECTOR, lw = 1.8)
        label(m("z = omega(zeta)"), Point(355, 118); size = 15, color = VECTOR)
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(20, 268), Point(700, 268), :stroke))
        holes = (
            ([(1, 0.4)], m("m_1 = 2 slash 5")),
            ([(2, 1 / 4)], m("m_2 = 1 slash 4")),
            (square, txt("square, 3 terms")),
            ([(4, 1 / 10), (9, 1 / 75)], txt("pentagon, 2 terms")),
        )
        for (i, (ms, name)) in enumerate(holes)
            c = Point(90 + 180 * (i - 1), 325)
            @layer begin
                setcolor(tint(ORANGE, 0.75))
                poly(mapped_circle(c, 30, ms, 1.0), :fill; close = true)
                setcolor(INK)
                setline(1.6)
                poly(mapped_circle(c, 30, ms, 1.0), :stroke; close = true)
            end
            label(name, c + Point(0, 58); size = 12, color = MUTED)
        end
    end
end

"A block of matrix whose front face, of side `a` and center `c`, carries the sections `holes`, extruded by the vector `depth`."
function extruded_block(c::Point, a, depth::Point, holes)
    h = a / 2
    front = [c + Point(-h, -h), c + Point(h, -h), c + Point(h, h), c + Point(-h, h)]
    @layer begin
        setline(1.4)
        # the top and the side, then the front face over them
        for face in ([front[1], front[2], front[2] + depth, front[1] + depth], [front[2], front[3], front[3] + depth, front[2] + depth])
            setcolor(tint(BLUE, 0.78))
            poly(face, :fill; close = true)
            setcolor(INK)
            poly(face, :stroke; close = true)
        end
        setcolor(MATRIX)
        poly(front, :fill; close = true)
        setcolor(INK)
        poly(front, :stroke; close = true)
        for (offset, s, ms) in holes
            setcolor(PORE)
            poly(mapped_circle(c + offset, s, ms, 1.0), :fill; close = true)
            setcolor(INK)
            poly(mapped_circle(c + offset, s, ms, 1.0), :stroke; close = true)
        end
    end
    return nothing
end

"""
    theory_plane_problem(; path = "theory/plane_problem")

The two states of a plane problem and the section they share: a long prism, in
plane strain, a thin plate, in plane stress, and the plane of the section with
its holes.
"""
function theory_plane_problem(; path = "theory/plane_problem", panel::Bool = true)
    holes = ((Point(-24, -20), 15, [(1, 0.0)]), (Point(22, 22), 16, [(2, 0.25)]), (Point(26, -30), 9, [(1, 0.45)]))
    return sheet(path, 720, 330; panel = panel) do
        # plane strain: a long prism
        extruded_block(Point(115, 185), 120, Point(70, -50), holes)
        arrow_ab(Point(175, 125), Point(231, 85); color = VECTOR, lw = 1.8)
        label(m("underline(e)_1"), Point(262, 84); size = 15, color = VECTOR)
        label(txt("plane strain"), Point(130, 278); size = 14)
        label(m("epsilon_(1 1) = epsilon_(1 2) = epsilon_(1 3) = 0"), Point(130, 302); size = 13, color = MUTED)
        # the section
        c = Point(380, 185)
        extruded_block(c, 120, Point(0, 0), holes)
        arrow_ab(c + Point(-60, 60), c + Point(-10, 60); color = VECTOR, lw = 1.8)
        arrow_ab(c + Point(-60, 60), c + Point(-60, 10); color = VECTOR, lw = 1.8)
        label(m("underline(e)_2"), c + Point(-8, 74); size = 15, color = VECTOR)
        label(m("underline(e)_3"), c + Point(-42, 18); size = 15, color = VECTOR)
        label(txt("the section"), Point(380, 278); size = 14)
        label(m("k, mu quad \"or\" quad k^*, mu"), Point(380, 302); size = 13, color = MUTED)
        # plane stress: a thin plate
        extruded_block(Point(600, 185), 120, Point(13, -9), holes)
        label(txt("plane stress"), Point(605, 278); size = 14)
        label(m("sigma_(1 1) = sigma_(1 2) = sigma_(1 3) = 0"), Point(605, 302); size = 13, color = MUTED)
        # both lead to the same problem of the plane
        arrow_ab(Point(262, 185), Point(306, 185); color = GUIDE, lw = 1.6)
        arrow_ab(Point(528, 185), Point(454, 185); color = GUIDE, lw = 1.6)
    end
end

"""
    theory_parameter_classes(; path = "theory/parameter_classes")

The symmetry classes a coefficient of a property lens may belong to, nested
around an isotropic tensor ℂ: isotropic, transversely isotropic about n,
orthotropic in a frame that has n as an axis, anisotropic. A dual number put on
one coefficient of a class (here ℓ₅) moves ℂ inside that class, out of the
smaller ones, the other coefficients staying fixed.
"""
function theory_parameter_classes(; path = "theory/parameter_classes", panel::Bool = true)
    return sheet(path, 720, 330; panel = panel) do
        c = Point(235, 180)
        classes = (
            (430, 270, tint(BLUE, 0.93), m("\"ANISO\" quad M_(i j)"), txt("Kelvin-Mandel components in a basis")),
            (330, 200, tint(BLUE, 0.84), m("\"ORTHO\" quad C_(1 1 1 1), dots, C_(1 2 1 2)"), txt("in a frame")),
            (230, 134, tint(BLUE, 0.72), m("\"TI\"(underline(n)) quad ell_1, dots, ell_6"), nothing),
            (120, 62, tint(PURPLE, 0.7), m("\"ISO\" quad k, mu"), nothing),
        )
        for (w, h, col, _, _) in classes
            @layer (setcolor(col); box(c, w, h, 14, :fill); setcolor(MUTED); setline(1.0); box(c, w, h, 14, :stroke))
        end
        for (k, (w, h, _, name, note)) in enumerate(classes)
            k == 4 && continue
            label(name, Point(c.x - w / 2 + 12, c.y - h / 2 + 15); size = 14, halign = :left)
            note === nothing || label(note, Point(c.x + w / 2 - 12, c.y - h / 2 + 15); size = 11, color = MUTED, halign = :right)
        end
        label(classes[4][4], c + Point(0, -17); size = 14)
        # the tensor, and its move along one coefficient of TI
        p = c + Point(-22, 8)
        @layer (setcolor(INK); circle(p, 3.5, :fill))
        label(m("bb(C)"), p + Point(-14, 0); size = 15)
        q = c + Point(72, 40)
        arrow_ab(p + Point(4, 2), q; color = HIGHLIGHT, lw = 2.0)
        label(m("ell_5 + epsilon"), q + Point(-28, 16); size = 14, color = HIGHLIGHT, halign = :left)
        # the rule, on the right
        x = 478
        label(txt("a coefficient of a class"), Point(x, 110); size = 14, halign = :left)
        label(txt("that contains the tensor:"), Point(x, 132); size = 14, halign = :left)
        label(m("ell_5 arrow.r.bar ell_5 + epsilon"), Point(x, 168); size = 15, halign = :left, color = HIGHLIGHT)
        label(txt("the others fixed;"), Point(x, 204); size = 14, halign = :left)
        label(m("epsilon") * txt(" a dual number gives"), Point(x, 226); size = 14, halign = :left)
        label(m("partial bb(C)^(\"hom\") \\/ partial ell_5"), Point(x, 254); size = 15, halign = :left)
    end
end

"""
The radial problem (theory/radial_problems.md). Left: a section of a sphere or
of a cylinder whose layers are uniform, transversely isotropic about the radius
(the arcs are its surfaces of isotropy) or graded, with the local frame at a
point. Right: the same layers along the radius, and what carries the state Y
across each of them, from the regular solutions at the center to the matrix.
"""
function theory_radial_problem(; path = "theory/radial_problem", panel::Bool = true)
    return sheet(path, 800, 380; panel = panel) do
        core, sheets, inner, outer = tint(BLUE, 0.55), tint(ORANGE, 0.45), tint(GREEN, 0.25), tint(GREEN, 0.85)
        graded(t) = mix(inner, outer, t)
        # ── the section ──
        c = Point(185, 195)
        unbounded_box(c, 330, 320; label_tensor = "bb(C)_0")
        r₁, r₂, R = 42.0, 84.0, 126.0
        for k in 12:-1:1
            disk(c, r₂ + (R - r₂) * k / 12; fill = graded((k - 0.5) / 12), stroke = nothing)
        end
        disk(c, r₂; fill = sheets, stroke = nothing)
        @layer begin
            setcolor(tint(ORANGE, 0.05))
            setline(0.9)
            for r in (r₁ + 7):7:(r₂ - 4)
                circle(c, r, :stroke)
            end
        end
        disk(c, r₁; fill = core, stroke = nothing)
        foreach(r -> disk(c, r; fill = nothing, stroke = INK, lw = 1.4), (r₁, r₂, R))
        # the local frame at a point of the second layer
        θ = -0.62
        er, eθ = Point(cos(θ), sin(θ)), Point(sin(θ), -cos(θ))
        x = c + 63 * er
        @layer (setcolor(GUIDE); setline(1.0); setdash([3, 4]); line(c, x, :stroke))
        arrow_ab(x, x + 40 * er; color = VECTOR, lw = 2.0)
        arrow_ab(x, x + 36 * eθ; color = VECTOR, lw = 2.0)
        @layer (setcolor(INK); circle(x, 2.8, :fill))
        label(m("underline(e)_r"), x + 40 * er + Point(13, 6); size = 15, color = VECTOR)
        label(m("underline(e)_theta"), x + 36 * eθ + Point(-4, -11); size = 15, color = VECTOR)
        # ── the chain along the radius ──
        x₀, x₁, x₂, x₃, x₄ = 400.0, 480.0, 575.0, 670.0, 770.0
        top, base = 205.0, 250.0
        band(xa, xb, fill) = @layer (setcolor(fill); box(Point((xa + xb) / 2, (top + base) / 2), xb - xa, base - top, :fill))
        band(x₀, x₁, core)
        band(x₁, x₂, sheets)
        for k in 1:12
            band(x₂ + (x₃ - x₂) * (k - 1) / 12, x₂ + (x₃ - x₂) * k / 12 + 0.6, graded((k - 0.5) / 12))
        end
        band(x₃, x₄, MATRIX)
        @layer begin
            setcolor(INK)
            setline(1.4)
            foreach(xk -> line(Point(xk, top - 8), Point(xk, base + 6), :stroke), (x₁, x₂, x₃))
            line(Point(x₀, top), Point(x₀, base + 6), :stroke)
        end
        arrow_ab(Point(x₀, base), Point(x₄ + 12, base); color = INK, lw = 1.4)
        mid = (top + base) / 2
        label(txt("uniform"), Point((x₀ + x₁) / 2, mid); size = 11)
        label(m("\"TI\"(underline(e)_r)"), Point((x₁ + x₂) / 2, mid); size = 13)
        label(txt("graded"), Point((x₂ + x₃) / 2, mid); size = 11)
        label(txt("matrix"), Point((x₃ + x₄) / 2, mid); size = 11)
        label(m("r"), Point(x₄ + 10, base + 15); size = 15)
        for (name, xk) in (("0", x₀), ("r_1", x₁), ("r_2", x₂), ("R", x₃))
            label(m(name), Point(xk, base + 18); size = 15)
        end
        for (name, xk) in (("bold(J)_1", x₁), ("bold(J)_2", x₂), ("bold(J)_3", x₃))
            label(m(name), Point(xk, top - 20); size = 15, color = HIGHLIGHT)
        end
        label(m("Y = (\"displacement\", thick r times \"traction\")"), Point((x₀ + x₄) / 2, 62); size = 15)
        label(txt("regular at the center"), Point((x₀ + x₁) / 2 + 4, 108); size = 11, color = MUTED)
        label(m("1/2 (bold(1) + op(\"sign\") bold(X))"), Point((x₀ + x₁) / 2 + 4, 132); size = 13)
        label(m("rho^(bold(M))"), Point((x₁ + x₂) / 2 + 18, 150); size = 17)
        @layer (setcolor(GUIDE); setline(1.0); line(Point((x₁ + x₂) / 2 + 18, 164), Point((x₁ + x₂) / 2 + 18, top - 4), :stroke))
        label(m("r thin (dif Y)/(dif r) = bold(M)(r) thin Y"), Point((x₂ + x₃) / 2 + 22, 120); size = 13)
        @layer (setcolor(GUIDE); setline(1.0); line(Point((x₂ + x₃) / 2, 138), Point((x₂ + x₃) / 2, top - 4), :stroke))
        @layer (setcolor(GUIDE); setline(1.0); line(Point((x₀ + x₁) / 2, 146), Point((x₀ + x₁) / 2, top - 4), :stroke))
        label(txt("uniform field"), Point((x₃ + x₄) / 2 + 2, 152); size = 11, color = MUTED)
        label(txt("+ decaying modes"), Point((x₃ + x₄) / 2 + 2, 168); size = 11, color = MUTED)
        then_arrow(Point(x₀ + 10, 312), Point(x₄ - 10, 312))
        label(txt("the state is carried outward, then matched to the matrix"), Point((x₀ + x₄) / 2, 334); size = 12, color = MUTED)
    end
end

# ── Appendices on the plane (theory/holomorphic_functions.md, complex_potentials.md) ──

"The point of the sheet at the complex number `z` of a plane drawn around `c` at the scale `s`."
plane_point(c::Point, s, z) = c + Point(s * real(z), -s * imag(z))

"The direction on the sheet of the complex number `e` (the sheet's y axis points down)."
plane_direction(e) = Point(real(e), -imag(e))

"""
The polar grid of the outside of the unit disk (left) and its image by the map
of an ellipse, ζ + m/ζ (right): circles become confocal ellipses, rays confocal
hyperbolas, and the two families still cross at right angles. One circle and
one ray are picked out, with the frame (e_ρ, e_θ) where they cross.
Docs: theory/holomorphic_functions.md.
"""
function theory_holomorphic_map(; path = "theory/holomorphic_map", panel::Bool = true)
    m₁ = 0.35                                    # `m` is the label function of style.jl
    disk_map, ellipse_map = [(1, 0.0)], [(1, m₁)]
    ρmax, s = 2.2, 52.0
    ρ₀, θ₀ = 1.5, 50 * π / 180
    return sheet(path, 720, 340; panel = panel) do
        for (c, ms) in ((Point(175, 165), disk_map), (Point(545, 165), ellipse_map))
            @layer begin
                setcolor(MATRIX)
                poly(mapped_circle(c, s, ms, ρmax), :fill; close = true)
                setcolor(PORE)
                poly(mapped_circle(c, s, ms, 1.0), :fill; close = true)
                setcolor(GUIDE)
                setline(0.8)
                foreach(ρ -> poly(mapped_circle(c, s, ms, ρ), :stroke; close = true), (1.25, 1.5, 1.8))
                foreach(θ -> poly(mapped_ray(c, s, ms, θ, ρmax), :stroke), range(0, 2π; length = 25)[1:24])
                # the circle ρ₀ and the ray θ₀
                setcolor(HIGHLIGHT)
                setline(2.0)
                poly(mapped_circle(c, s, ms, ρ₀), :stroke; close = true)
                poly(mapped_ray(c, s, ms, θ₀, ρmax), :stroke)
                setcolor(INK)
                setline(2.0)
                poly(mapped_circle(c, s, ms, 1.0), :stroke; close = true)
            end
            # the frame where they cross: e_ρ along ζ ω′(ζ), e_θ a quarter turn further
            ζ₀ = ρ₀ * cis(θ₀)
            ω(ζ) = ζ + sum(mk * ζ^(-k) for (k, mk) in ms)
            dω(ζ) = 1 - sum(k * mk * ζ^(-k - 1) for (k, mk) in ms)
            e = ζ₀ * dω(ζ₀) / abs(ζ₀ * dω(ζ₀))
            p = plane_point(c, s, ω(ζ₀))
            eρ, eθ = plane_direction(e), plane_direction(im * e)
            @layer begin
                setcolor(INK)
                setline(1.2)
                poly([p + 9 * eρ, p + 9 * (eρ + eθ), p + 9 * eθ], :stroke)
            end
            arrow_ab(p, p + 38 * eρ; color = VECTOR, lw = 2.0)
            arrow_ab(p, p + 38 * eθ; color = VECTOR, lw = 2.0)
            label(m("underline(e)_rho"), p + 52 * eρ; size = 15, color = VECTOR, bg = MATRIX)
            label(m("underline(e)_theta"), p + 52 * eθ; size = 15, color = VECTOR, bg = MATRIX)
        end
        # the foci of the confocal family, at ± 2 √m
        for x in (-1, 1)
            disk(Point(545 + x * s * 2 * sqrt(m₁), 165), 3.0; fill = INK, stroke = nothing)
        end
        label(m("plus.minus 2 sqrt(m)"), Point(545, 182); size = 13, color = MUTED)
        arrow_ab(Point(300, 165), Point(412, 165); color = VECTOR, lw = 1.8)
        label(m("omega(zeta) = zeta + m slash zeta"), Point(356, 146); size = 14, color = VECTOR)
        label(m("zeta = rho thin e^(upright(i) theta)"), Point(175, 28); size = 15)
        label(m("z = x_1 + upright(i) x_2"), Point(545, 28); size = 15)
        label(txt("circles ") * m("rho") * txt(" and rays ") * m("theta"), Point(175, 312); size = 13, color = MUTED)
        label(txt("confocal ellipses and hyperbolas"), Point(545, 312); size = 13, color = MUTED)
    end
end

"""
An ellipse of the physical plane and its affine images in the planes of
z₁ = x₁ + μ₁x₂ and z₂ = x₁ + μ₂x₂ (bottom), each the image of the unit circle
(top) by a map ασ + β/σ; the point σ of the circle goes to the three points
that correspond to one another, which is why the ellipse is solved in an
anisotropic matrix. The roots μ₁, μ₂ are illustrative values of positive
imaginary part. Docs: theory/complex_potentials.md.
"""
function theory_affine_ellipses(; path = "theory/affine_ellipses", panel::Bool = true)
    m₁, θ₀, s = 0.4, 1.0, 48.0                   # `m` is the label function of style.jl
    ξ, η = complex(1 + m₁), im * (1 - m₁)
    # the point x₁ + μ x₂ of the contour at θ: μ = i is the physical plane
    image(μ, θ) = (x₁ = real(ξ * cis(-θ)); x₂ = real(η * cis(-θ)); x₁ + μ * x₂)
    planes = (
        (Point(130, 255), im, m("x_1 + upright(i) x_2"), m("sigma + m slash sigma")),
        (Point(380, 255), 0.4 + 1.6im, m("z_1 = x_1 + mu_1 x_2"), m("alpha_1 sigma + beta_1 slash sigma")),
        (Point(630, 255), -0.3 + 0.6im, m("z_2 = x_1 + mu_2 x_2"), m("alpha_2 sigma + beta_2 slash sigma")),
    )
    return sheet(path, 760, 365; panel = panel) do
        # the unit circle and the point σ
        c₀, r₀ = Point(380, 80), 42.0
        @layer (setcolor(GUIDE); setline(0.8); line(c₀ - Point(58, 0), c₀ + Point(58, 0), :stroke))
        disk(c₀, r₀; fill = nothing, stroke = INK, lw = 2.0)
        q = plane_point(c₀, r₀, cis(θ₀))
        @layer (setcolor(GUIDE); setline(1.0); setdash([3, 3]); line(c₀, q, :stroke))
        disk(q, 4.5; fill = HIGHLIGHT, stroke = nothing)
        label(m("sigma = e^(upright(i) theta)"), q + Point(14, -10); size = 15, halign = :left)
        label(m("abs(zeta) = 1"), c₀ + Point(-r₀ - 14, -24); size = 13, color = MUTED, halign = :right)
        for (c, μ, name, map) in planes
            @layer begin
                setcolor(MATRIX)
                box(c, 220, 150, 10, :fill)
                setcolor(GUIDE)
                setline(0.8)
                line(c - Point(100, 0), c + Point(100, 0), :stroke)
            end
            contour = [plane_point(c, s, image(μ, θ)) for θ in range(0, 2π; length = 241)]
            @layer begin
                setcolor(PORE)
                poly(contour, :fill; close = true)
                setcolor(INK)
                setline(2.0)
                poly(contour, :stroke; close = true)
            end
            p = plane_point(c, s, image(μ, θ₀))
            @layer (setcolor(GUIDE); setline(1.0); setdash([3, 3]); line(c, p, :stroke))
            disk(p, 4.5; fill = HIGHLIGHT, stroke = nothing)
            label(name, c + Point(0, 92); size = 15)
            # the map from the circle to this plane
            d = (c + Point(0, -82)) - c₀
            u = d / hypot(d.x, d.y)
            a, b = c₀ + (r₀ + 8) * u, c + Point(0, -80)
            arrow_ab(a, b; color = VECTOR, lw = 1.6)
            mid = (a + b) / 2
            side = c.x < c₀.x ? Point(-12, -6) : c.x > c₀.x ? Point(12, -6) : Point(12, 0)
            label(map, mid + side; size = 13, color = VECTOR, halign = c.x < c₀.x ? :right : :left, bg = PANEL)
        end
    end
end

"""
The contour of a hole and its sign conventions (left): the contour run
counterclockwise, the hole on its left; at a point, the tangent t and the
normal n pointing into the matrix; the remote stress, a tension p along d at
the angle α. Right, magnified: the free facet of the contour and the hoop
stress σ_tt on the facets normal to t. Docs: theory/complex_potentials.md.
"""
function theory_contour_stress(; path = "theory/contour_stress", panel::Bool = true)
    c, a, b = Point(205, 165), 95.0, 50.0
    contour_at(θ) = c + Point(a * cos(θ), -b * sin(θ))
    θ₀, α = 40 * π / 180, 125 * π / 180
    return sheet(path, 720, 330; panel = panel) do
        rve_box(c, 340, 260)
        hole = [contour_at(θ) for θ in range(0, 2π; length = 241)]
        @layer (setcolor(PORE); poly(hole, :fill; close = true); setcolor(INK); setline(2.0); poly(hole, :stroke; close = true))
        # the direction of travel, at the top of the contour
        top = contour_at(π / 2)
        @layer (setcolor(INK); poly([top + Point(-6, 0), top + Point(5, -5), top + Point(5, 5)], :fill; close = true))
        # the remote tension along d, at the angle α
        d = Point(cos(α), -sin(α))
        across = Point(sin(α), cos(α))
        @layer (setcolor(GUIDE); setline(1.0); setdash([4, 3]); line(c, c + 118 * d, :stroke); line(c, c + Point(118, 0), :stroke))
        @layer (setcolor(MUTED); setline(1.2); arc(c, 34, -α, 0, :stroke))
        label(m("alpha"), c + 20 * Point(cos(α / 2), -sin(α / 2)); size = 14, color = MUTED)
        for sgn in (-1, 1), k in -1:1
            base = c + sgn * 122 * d + 20k * across
            arrow_ab(base, base + sgn * 26 * d; color = INK, lw = 1.6)
        end
        label(m("bold(Sigma) = p thin underline(d) times.circle underline(d)"), Point(205, 314); size = 14)
        # tangent and normal at the point
        p = contour_at(θ₀)
        t = Point(-a * sin(θ₀), -b * cos(θ₀))
        t = t / hypot(t.x, t.y)
        n = Point(-t.y, t.x)                     # a quarter turn clockwise on the sheet: out of the hole
        arrow_ab(p, p + 34 * t; color = VECTOR, lw = 2.0)
        arrow_ab(p, p + 34 * n; color = VECTOR, lw = 2.0)
        label(m("underline(t)"), p + 46 * t; size = 15, color = VECTOR)
        label(m("underline(n)"), p + 46 * n; size = 15, color = VECTOR, bg = MATRIX)
        label(txt("hole"), c + Point(-30, 18); size = 12, color = MUTED)
        # magnified: the free facet and the hoop stress
        rs, Z, R = 16.0, Point(555, 165), 112.0
        k = R / rs
        spot(p, rs)
        zoom_cone(p, rs, Z, R)
        @layer begin
            circle(Z, R, :clip)
            setcolor(MATRIX)
            circle(Z, R, :fill)
            setcolor(PORE)
            poly([Z + k * (q - p) for q in hole], :fill; close = true)
            setcolor(INK)
            setline(2.2)
            poly([Z + k * (q - p) for q in hole], :stroke; close = true)
            # an element of matrix on the contour, its sides along t and n
            h, w = 26.0, 40.0
            corners = [Z + 4n - h * t, Z + 4n + h * t, Z + (4 + w) * n + h * t, Z + (4 + w) * n - h * t]
            setcolor(tint(BLUE, 0.68))
            poly(corners, :fill; close = true)
            setcolor(INK)
            setline(1.4)
            poly(corners, :stroke; close = true)
        end
        disk(Z, R; fill = nothing, stroke = HIGHLIGHT, lw = 2.4)
        for sgn in (-1, 1)
            mid = Z + (4 + 40 / 2) * n + sgn * 26 * t
            arrow_ab(mid, mid + sgn * 28 * t; color = CRACK, lw = 2.0)
        end
        label(m("sigma_(t t)"), Z + 22 * n + 70 * t; size = 15, color = CRACK, bg = MATRIX)
        label(txt("free: ") * m("sigma_(n n) = sigma_(n t) = 0"), Z + Point(0, R + 22); size = 13, color = MUTED)
        label(m("sigma_(t t) = underline(t) dot bold(sigma) dot underline(t)"), Point(555, 28); size = 14)
        label(m("(n_1 + upright(i) n_2) dif s = - upright(i) dif z"), Point(555, 312); size = 13, color = MUTED)
    end
end

"""
    theory_crack_closure()

Irwin's closure argument: the crack of state 1 ends at `x = 0`, that of state 2
at `x = δ`; on the segment Γ between them, the traction of state 1 and the
opening of state 2.
"""
function theory_crack_closure(; path = "theory/crack_closure", panel::Bool = true)
    y0, x0, s, δ = 175.0, 330.0, 1.0, 150.0          # crack line, tip 1, scale, advance on the sheet
    return sheet(path, 720, 330; panel = panel) do
        rve_box(Point(360, 175), 660, 270)
        # state 2: opening √(δ - x) behind its tip, over the old crack and Γ
        lip(sg) = [Point(x, y0 - sg * 2.0 * sqrt(max(x0 + δ - x, 0.0))) for x in range(60, x0 + δ; length = 200)]
        upper, lower = lip(1), lip(-1)
        @layer (setcolor(PORE); poly(vcat(upper, reverse(lower)), :fill; close = true))
        @layer (setcolor(CRACK); setline(1.4); setdash([5, 3]); poly(upper, :stroke); poly(lower, :stroke))
        # state 1: the crack up to x = 0
        @layer (setcolor(CRACK); setline(2.6); line(Point(60, y0), Point(x0, y0), :stroke))
        disk(Point(x0, y0), 3.5; fill = CRACK, stroke = nothing)
        disk(Point(x0 + δ, y0), 3.5; fill = CRACK, stroke = nothing)
        # traction of state 1 on Γ, as 1/√x, drawn on the upper lip of state 2
        for x in range(x0 + 12, x0 + δ - 10; length = 6), sg in (1, -1)
            ξ = x - x0
            L = min(60.0, 260 / sqrt(ξ))
            yl = y0 - sg * 2.0 * sqrt(x0 + δ - x)
            arrow_ab(Point(x, yl - sg * L), Point(x, yl); color = VECTOR, lw = 1.5, head = 7)
        end
        label(txt("closing ") * m("Gamma") * txt(": ") * m("minus.plus underline(t)^1, quad underline(t)^1 = underline(K) \\/ sqrt(2 pi x)"), Point(70, 66); size = 15, color = VECTOR, halign = :left)
        label(m("[| underline(u)^2 |] = 8 sqrt((delta - x) \\/ (2 pi)) underline(N)"), Point(70, y0 + 66); size = 15, color = CRACK, halign = :left)
        # the segment Γ and its length
        @layer (setcolor(MUTED); setline(1.0); line(Point(x0, y0 + 96), Point(x0 + δ, y0 + 96), :stroke))
        for x in (x0, x0 + δ)
            @layer (setcolor(MUTED); setline(1.0); line(Point(x, y0 + 90), Point(x, y0 + 102), :stroke))
        end
        label(m("Gamma") * txt(", length ") * m("delta"), Point(x0 + δ / 2, y0 + 114); size = 14, color = MUTED)
        label(m("x = 0"), Point(x0, y0 - 18); size = 13, halign = :right, bg = MATRIX)
        label(m("x = delta"), Point(x0 + δ + 8, y0 - 14); size = 13, halign = :left, bg = MATRIX)
        # the frame at the front
        o = Point(620, 280)
        arrow_ab(o, o + Point(40, 0); color = INK, lw = 1.6)
        arrow_ab(o, o + Point(0, -40); color = INK, lw = 1.6)
        label(m("underline(nu)"), o + Point(52, 0); size = 15)
        label(m("underline(n)"), o + Point(0, -52); size = 15)
    end
end

"A smooth closed contour around `c`: a circle of radius `r` modulated by two harmonics."
blob(c::Point, r, θ) = c + r * (1 + 0.12cos(2θ) + 0.07sin(3θ)) * Point(cos(θ), -sin(θ))

"""
    theory_cauchy_residues()

A closed contour ``L`` run counterclockwise, the bounded region ``S^+`` on its
left and the unbounded ``S^-`` outside; poles ``z_1, …, z_n`` inside, each
cut out by a small circle ``C_k``.
"""
function theory_cauchy_residues(; path = "theory/cauchy_residues", panel::Bool = true)
    c, r = Point(250, 175), 128.0
    return sheet(path, 520, 340; panel = panel) do
        pts = [blob(c, r, θ) for θ in range(0, 2π; length = 361)]
        @layer (setcolor(MATRIX); poly(pts, :fill; close = true))
        @layer (setcolor(VECTOR); setline(2.0); poly(pts, :stroke; close = true))
        # the direction of travel, counterclockwise as the plane is read: leftwards at the top
        top = blob(c, r, π / 2)
        @layer (setcolor(VECTOR); poly([top + Point(-7, 0), top + Point(5, -5.5), top + Point(5, 5.5)], :fill; close = true))
        label(m("L"), blob(c, r, π / 4) + Point(16, -12); size = 18, color = VECTOR)
        label(m("S^+"), c + Point(-70, 62); size = 18)
        label(m("S^-"), Point(470, 60); size = 18)
        poles = [(Point(195, 130), "z_1", "C_1"), (Point(300, 120), "z_2", "C_2"), (Point(290, 225), "z_n", "C_n")]
        for (p, zl, cl) in poles
            contour_circle(p, 22.0)
            pole_marker(p, 1)
            label(m(zl), p + Point(0, 14); size = 15, valign = :top)
            label(m(cl), p + Point(26, -18); size = 14, color = VECTOR, halign = :left)
        end
        label(m("dots.h"), Point(250, 180); size = 18, color = MUTED)
    end
end

"""
    theory_plemelj_arc()

An arc ``L`` from ``a`` to ``b``; around its point ``t_0`` the small arc
between ``t_1`` and ``t_2`` is removed for the principal value, and ``z``
tends to ``t_0`` from the left of the direction of travel (``+``) or from its
right (``-``).
"""
function theory_plemelj_arc(; path = "theory/plemelj_arc", panel::Bool = true)
    a, b = Point(70, 250), Point(470, 110)
    curve(t) = a + t * (b - a) + Point(0, 60 * t * (1 - t))     # sags towards the bottom of the sheet
    t₀, δ = 0.5, 0.06
    return sheet(path, 540, 320; panel = panel) do
        pts = [curve(t) for t in range(0, 1; length = 200)]
        @layer (setcolor(INK); setline(2.0); poly(pts, :stroke))
        removed = [curve(t) for t in range(t₀ - δ, t₀ + δ; length = 20)]
        @layer (setcolor(PANEL); setline(4.0); poly(removed, :stroke))
        @layer (setcolor(GUIDE); setline(1.2); setdash([4, 3]); poly(removed, :stroke))
        p₀, p₁, p₂ = curve(t₀), curve(t₀ - δ), curve(t₀ + δ)
        foreach(p -> disk(p, 3.5; fill = INK, stroke = nothing), (a, b, p₁, p₂))
        disk(p₀, 4.0; fill = CRACK, stroke = nothing)
        label(m("a"), a + Point(-10, 6); size = 16, halign = :right)
        label(m("b"), b + Point(10, -4); size = 16, halign = :left)
        label(m("t_0"), p₀ + Point(20, -14); size = 16, color = CRACK)
        label(m("t_1"), p₁ + Point(-4, 18); size = 14)
        label(m("t_2"), p₂ + Point(6, 16); size = 14)
        # the direction of travel and the two sides
        tang = (b - a) / hypot((b - a).x, (b - a).y)
        nrm = Point(tang.y, -tang.x)                              # a quarter turn to the left on the sheet
        mid = curve(0.78)
        arrow_ab(mid, mid + 34 * tang; color = INK, lw = 1.6)
        zp, zm = p₀ + 62 * nrm, p₀ - 62 * nrm
        foreach(((z, sgn),) -> arrow_ab(z, p₀ + sgn * 10 * nrm; color = VECTOR, lw = 1.6), ((zp, 1), (zm, -1)))
        label(m("z -> t_0^+"), zp + Point(0, -10); size = 15, color = VECTOR, valign = :bottom)
        label(m("z -> t_0^-"), zm + Point(0, 10); size = 15, color = VECTOR, valign = :top)
        label(txt("side +"), p₀ + 120 * nrm + Point(-40, 0); size = 13, color = MUTED)
        label(txt("side −"), p₀ - 120 * nrm + Point(40, 0); size = 13, color = MUTED)
    end
end

# ── Contours of the plane: helpers for the figures of holomorphic_functions.md ──

"The point of plane angle `θ` (counterclockwise, as the plane is read) on the circle of center `c` and radius `r`."
on_circle(c::Point, r, θ) = c + r * Point(cos(θ), -sin(θ))

"Points of the arc of center `c` and radius `r`, run from the plane angle `θ₁` to `θ₂`."
arc_points(c::Point, r, θ₁, θ₂; n = 120) = [on_circle(c, r, θ) for θ in range(θ₁, θ₂; length = n)]

"A filled arrow head at `p`, pointing along the direction `d` of the sheet."
function arrow_head(p::Point, d::Point; color = VECTOR, len = 12.0, half = 5.5)
    u = d / hypot(d.x, d.y)
    n = Point(-u.y, u.x)
    @layer (setcolor(color); poly([p + len / 2 * u, p - len / 2 * u + half * n, p - len / 2 * u - half * n], :fill; close = true))
    return nothing
end

"An arrow head on the path `pts`, at the fraction `s` of its points, pointing along the path."
function head_on(pts, s; kw...)
    i = clamp(round(Int, s * (length(pts) - 1)) + 1, 2, length(pts) - 1)
    return arrow_head(pts[i], pts[i + 1] - pts[i - 1]; kw...)
end

"A path stroked as a contour: in `color`, at the width of the contours of this family."
stroke_path(pts; color = VECTOR, lw = 2.0, close = false) = @layer (setcolor(color); setline(lw); poly(pts, :stroke; close = close))

"""
    theory_cauchy_formula()

The region between a contour ``L`` and a small circle ``C_ε`` around ``z``:
its boundary is ``L`` run counterclockwise and ``C_ε`` run clockwise, the
region on the left of the direction of travel (left). A cut from ``C_ε`` to
``L`` makes it simply connected; its two sides are run in opposite directions
(right).
"""
function theory_cauchy_formula(; path = "theory/cauchy_formula", panel::Bool = true)
    r, ε = 105.0, 26.0
    θs = range(0, 2π; length = 361)
    return sheet(path, 720, 330; panel = panel) do
        # left: L counterclockwise, C_ε clockwise
        c = Point(180, 175)
        outer = [blob(c, r, θ) for θ in θs]
        @layer (setcolor(MATRIX); poly(outer, :fill; close = true))
        disk(c, ε; fill = PANEL, stroke = nothing)
        stroke_path(outer; close = true)
        head_on(outer, 0.25)
        head_on(outer, 0.75)
        inner = arc_points(c, ε, 2π, 0.0; n = 181)                  # clockwise
        stroke_path(inner)
        head_on(inner, 0.25; len = 10.0, half = 4.5)
        head_on(inner, 0.75; len = 10.0, half = 4.5)
        disk(c, 3.5; fill = INK, stroke = nothing)
        label(m("z"), c + Point(0, 10); size = 15, valign = :top)
        label(m("C_epsilon"), on_circle(c, ε, π / 4) + Point(8, -8); size = 15, color = VECTOR, halign = :left, valign = :bottom)
        label(m("L"), blob(c, r, π / 4) + Point(14, -12); size = 18, color = VECTOR)
        label(m("S^+"), c + Point(-60, 55); size = 17)
        label(txt("the region on the left of the direction of travel"), Point(180, 18); size = 13, color = MUTED)
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(360, 40), Point(360, 300), :stroke))
        # right: the keyhole, L and C_ε joined by a cut along the ray θ = 0
        c = Point(540, 175)
        h = 5.0                                                     # half-width of the cut
        α = h / (1.12 * r)
        β = asin(h / ε)
        out = [blob(c, r, θ) for θ in range(α, 2π - α; length = 361)]
        inn = arc_points(c, ε, -β, -2π + β; n = 181)               # clockwise
        @layer (setcolor(MATRIX); poly([out; inn], :fill; close = true))
        stroke_path(out)
        stroke_path(inn)
        lower = [out[end], inn[1]]                                  # run inwards
        upper = [inn[end], out[1]]                                  # run outwards
        stroke_path(lower)
        stroke_path(upper)
        head_on(out, 0.25)
        head_on(out, 0.75)
        head_on(inn, 0.5; len = 10.0, half = 4.5)
        arrow_head(midpoint(lower[1], lower[2]), lower[2] - lower[1]; len = 9.0, half = 4.0)
        arrow_head(midpoint(upper[1], upper[2]), upper[2] - upper[1]; len = 9.0, half = 4.0)
        disk(c, 3.5; fill = INK, stroke = nothing)
        label(m("z"), c + Point(0, -9); size = 15, valign = :bottom)
        label(m("C_epsilon"), on_circle(c, ε, 3π / 4) + Point(-6, -6); size = 15, color = VECTOR, halign = :right, valign = :bottom)
        label(m("L"), blob(c, r, π / 4) + Point(14, -12); size = 18, color = VECTOR)
        label(txt("cut"), midpoint(lower[2], lower[1]) + Point(0, 12); size = 12, color = MUTED, valign = :top, bg = MATRIX)
        label(txt("the two sides of the cut cancel"), Point(540, 18); size = 13, color = MUTED)
    end
end

"""
    theory_cauchy_integral_sides()

The two cases of the Cauchy integral of a closed contour ``L``: ``z`` in
``S^+`` (left); ``z`` in ``S^-``, in the region between ``L`` and a circle
``Γ_R`` that encloses both, ``R → ∞`` (right).
"""
function theory_cauchy_integral_sides(; path = "theory/cauchy_integral_sides", panel::Bool = true)
    r = 72.0
    θs = range(0, 2π; length = 361)
    return sheet(path, 720, 330; panel = panel) do
        # left: z inside
        c = Point(180, 180)
        pts = [blob(c, r, θ) for θ in θs]
        @layer (setcolor(MATRIX); poly(pts, :fill; close = true))
        stroke_path(pts; close = true)
        head_on(pts, 0.25)
        label(m("L"), blob(c, r, π / 4) + Point(12, -10); size = 18, color = VECTOR)
        label(m("S^+"), c + Point(-34, 30); size = 17)
        label(m("S^-"), Point(300, 80); size = 17)
        disk(c + Point(14, -6), 3.5; fill = INK, stroke = nothing)
        label(m("z in S^+"), c + Point(14, 4); size = 15, valign = :top)
        label(m("f") * txt(" holomorphic in ") * m("S^+"), Point(180, 22); size = 14)
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(360, 40), Point(360, 310), :stroke))
        # right: z outside, between L and Γ_R
        c, R = Point(540, 180), 128.0
        big = arc_points(c, R, 0.0, 2π; n = 361)
        pts = [blob(c, r, θ) for θ in θs]
        @layer (setcolor(MATRIX); poly(big, :fill; close = true))
        @layer (setcolor(PANEL); poly(pts, :fill; close = true))
        stroke_path(big; close = true)
        stroke_path(pts; close = true)
        head_on(big, 0.25)
        head_on(pts, 0.25)
        label(m("L"), blob(c, r, π / 4) + Point(12, -10); size = 18, color = VECTOR)
        label(m("Gamma_R"), on_circle(c, R, π / 4) + Point(10, -8); size = 17, color = VECTOR, halign = :left, valign = :bottom)
        label(m("S^+"), c; size = 17)
        zo = c + Point(-20, 96)
        disk(zo, 3.5; fill = INK, stroke = nothing)
        label(m("z in S^-"), zo + Point(10, 0); size = 15, halign = :left, bg = MATRIX)
        p = on_circle(c, R, -π / 5)
        arrow_ab(p, p + 34 * Point(cos(π / 5), sin(π / 5)); color = MUTED, lw = 1.4, head = 7)
        label(m("R -> infinity"), p + Point(30, 34); size = 14, color = MUTED, halign = :left, valign = :top)
        label(m("f") * txt(" holomorphic in ") * m("S^-") * txt(", infinity included"), Point(540, 22); size = 14)
    end
end

"""
    theory_real_axis_contours()

The real axis as contour (left): the segment ``[-R, R]`` closed in ``S^-`` by
the half-circle ``C_R``, the boundary of the half-disk run counterclockwise
around ``z``. On the axis (right): the path indented above ``t_0`` by the
half-circle ``C_ε``, which gives the limit from ``S^-``.
"""
function theory_real_axis_contours(; path = "theory/real_axis_contours", panel::Bool = true)
    return sheet(path, 720, 300; panel = panel) do
        # left: closing in the lower half-plane
        o, R, y₀ = Point(180, 100), 110.0, 100.0
        @layer (setcolor(GUIDE); setline(1.2); line(Point(22, y₀), Point(345, y₀), :stroke))
        arrow_head(Point(343, y₀), Point(1, 0); color = GUIDE, len = 10.0, half = 4.5)
        half = arc_points(o, R, π, 2π; n = 181)                    # C_R, from -R to R
        @layer (setcolor(MATRIX); poly(half, :fill; close = true))
        segment = [o + Point(R, 0), o + Point(-R, 0)]                # from R to -R
        stroke_path(half)
        stroke_path(segment)
        head_on(half, 0.5)
        arrow_head(o + Point(-R / 2, 0), Point(-1, 0))
        arrow_head(o + Point(R / 2, 0), Point(-1, 0))
        foreach(x -> @layer((setcolor(INK); setline(1.4); line(o + Point(x, -5), o + Point(x, 5), :stroke))), (-R, R))
        label(m("-R"), o + Point(-R, -9); size = 14, valign = :bottom)
        label(m("R"), o + Point(R, -9); size = 14, valign = :bottom)
        label(m("RR"), Point(340, y₀ - 10); size = 13, color = MUTED, halign = :right, valign = :bottom)
        label(m("C_R"), on_circle(o, R, -π / 4) + Point(10, 8); size = 16, color = VECTOR, halign = :left, valign = :top)
        label(m("S^+"), Point(60, 50); size = 17)
        label(m("S^-"), Point(45, 160); size = 17)
        z = o + Point(25, 50)
        disk(z, 3.5; fill = INK, stroke = nothing)
        label(m("z"), z + Point(8, 0); size = 15, halign = :left)
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(360, 20), Point(360, 280), :stroke))
        # right: the indentation above t₀
        t₀, ε, y₀ = Point(545, 150), 34.0, 150.0
        @layer (setcolor(GUIDE); setline(1.2); line(Point(385, y₀), Point(705, y₀), :stroke))
        left = [Point(390, y₀), t₀ + Point(-ε, 0)]
        bump = arc_points(t₀, ε, π, 0.0; n = 91)
        right = [t₀ + Point(ε, 0), Point(700, y₀)]
        foreach(stroke_path, (left, bump, right))
        arrow_head(midpoint(left[1], left[2]), Point(1, 0))
        arrow_head(midpoint(right[1], right[2]), Point(1, 0))
        head_on(bump, 0.5; len = 10.0, half = 4.5)
        disk(t₀, 4.0; fill = CRACK, stroke = nothing)
        label(m("t_0"), t₀ + Point(0, -10); size = 15, color = CRACK, valign = :bottom)
        foreach(x -> @layer((setcolor(INK); setline(1.4); line(t₀ + Point(x, -4), t₀ + Point(x, 4), :stroke))), (-ε, ε))
        label(m("t_0 - epsilon"), t₀ + Point(-ε - 4, 8); size = 13, halign = :right, valign = :top)
        label(m("t_0 + epsilon"), t₀ + Point(ε + 4, 8); size = 13, halign = :left, valign = :top)
        label(m("C_epsilon"), on_circle(t₀, ε, π / 4) + Point(6, -6); size = 15, color = VECTOR, halign = :left, valign = :bottom)
        z = t₀ + Point(0, 95)
        arrow_ab(z, t₀ + Point(0, 12); color = VECTOR, lw = 1.6)
        disk(z, 3.5; fill = INK, stroke = nothing)
        label(m("z -> t_0^-"), z + Point(10, 0); size = 15, color = VECTOR, halign = :left)
        label(m("S^+"), Point(410, 60); size = 17)
        label(m("S^-"), Point(410, 240); size = 17)
    end
end

"""
    theory_unit_circle()

The unit circle ``γ``, run counterclockwise, between the disk ``S^+`` and the
outside ``S^-``: a point ``σ = e^{iθ}`` approached from inside and from
outside, and a point ``ζ`` with its image ``1/\\bar ζ`` in the circle.
"""
function theory_unit_circle(; path = "theory/unit_circle", panel::Bool = true)
    c, r = Point(250, 175), 110.0
    θ, ψ = 40 * π / 180, 205 * π / 180
    return sheet(path, 560, 350; panel = panel) do
        @layer (setcolor(MATRIX); circle(c, r, :fill))
        @layer (
            setcolor(GUIDE); setline(1.0);
            line(c + Point(-r - 40, 0), c + Point(r + 40, 0), :stroke); line(c + Point(0, -r - 40), c + Point(0, r + 40), :stroke)
        )
        γ = arc_points(c, r, 0.0, 2π; n = 361)
        stroke_path(γ; close = true)
        head_on(γ, 0.87)
        label(m("gamma"), on_circle(c, r, 0.65π) + Point(-10, -10); size = 17, color = VECTOR, halign = :right)
        # σ and the angle θ
        σ = on_circle(c, r, θ)
        @layer (setcolor(MUTED); setline(1.0); setdash([4, 3]); line(c, σ, :stroke))
        @layer (setcolor(MUTED); setline(1.0); poly(arc_points(c, 30.0, 0.0, θ; n = 40), :stroke))
        label(m("theta"), on_circle(c, 42.0, θ / 2); size = 14, color = MUTED)
        # the limits from inside and from outside, along the normal at σ
        u = Point(cos(θ), -sin(θ))
        arrow_ab(σ - 62 * u, σ - 8 * u; color = VECTOR, lw = 1.6)
        arrow_ab(σ + 62 * u, σ + 8 * u; color = VECTOR, lw = 1.6)
        disk(σ, 4.0; fill = CRACK, stroke = nothing)
        label(m("sigma = upright(e)^(upright(i) theta)"), σ + Point(14, 4); size = 15, color = CRACK, halign = :left, valign = :top)
        n = Point(sin(θ), cos(θ))                                  # a quarter turn clockwise from u, on the sheet
        label(m("F^+(sigma)"), σ - 40 * u - 10 * n; size = 14, color = VECTOR, halign = :right, valign = :bottom, bg = MATRIX)
        label(m("F^-(sigma)"), σ + 62 * u + Point(6, -4); size = 14, color = VECTOR, halign = :left, valign = :bottom)
        # a point and its image in the circle, on the ray ψ
        ρ = 1.55
        ζ, ζ★ = on_circle(c, ρ * r, ψ), on_circle(c, r / ρ, ψ)
        @layer (setcolor(MUTED); setline(1.0); setdash([4, 3]); line(c, ζ, :stroke))
        foreach(p -> disk(p, 3.5; fill = INK, stroke = nothing), (ζ, ζ★))
        label(m("zeta"), ζ + Point(0, 10); size = 15, valign = :top)
        label(m("1 slash overline(zeta)"), ζ★ + Point(2, 10); size = 15, valign = :top, bg = MATRIX)
        disk(c, 2.5; fill = INK, stroke = nothing)
        label(m("0"), c + Point(-6, 6); size = 13, color = MUTED, halign = :right, valign = :top)
        label(m("S^+"), c + Point(30, 62); size = 17)
        label(m("S^-"), Point(70, 60); size = 17)
    end
end

"""
    theory_logarithm()

The logarithm around the origin (left): one counterclockwise turn adds
``2πi`` to ``\\log z``, and a cut along the negative real axis makes it
single-valued, its argument jumping from ``π`` to ``-π`` across the cut. Around
a hole (right), a primitive of ``f'`` is single-valued if and only if the
circulation of ``f'`` vanishes.
"""
function theory_logarithm(; path = "theory/logarithm", panel::Bool = true)
    return sheet(path, 720, 320; panel = panel) do
        # left: the z plane
        o, r = Point(205, 165), 72.0
        @layer (
            setcolor(GUIDE); setline(1.0);
            line(o + Point(0, 0), o + Point(140, 0), :stroke); line(o + Point(0, -130), o + Point(0, 130), :stroke)
        )
        @layer (setcolor(CRACK); setline(2.4); setdash([7, 4]); line(o, Point(30, o.y), :stroke))
        label(txt("cut"), Point(24, o.y - 6); size = 12, color = CRACK, halign = :left, valign = :bottom)
        label(m("arg z -> pi"), Point(92, o.y - 18); size = 14, color = MUTED, valign = :bottom)
        label(m("arg z -> -pi"), Point(92, o.y + 10); size = 14, color = MUTED, valign = :top)
        θ₀ = 30 * π / 180
        turn = arc_points(o, r, θ₀ + 0.06, θ₀ + 2π - 0.06; n = 361)
        stroke_path(turn)
        head_on(turn, 0.25)
        head_on(turn, 0.7)
        z₀ = on_circle(o, r, θ₀)
        disk(o, 3.0; fill = INK, stroke = nothing)
        label(m("0"), o + Point(6, 6); size = 13, color = MUTED, halign = :left, valign = :top)
        disk(z₀, 4.0; fill = INK, stroke = nothing)
        label(m("z_0"), z₀ + Point(10, -2); size = 15, halign = :left, valign = :bottom)
        label(m("log z_0 -> log z_0 + 2 pi upright(i)"), Point(205, 22); size = 14)
        label(m("z"), o + Point(150, -115); size = 15, color = MUTED)
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(380, 40), Point(380, 290), :stroke))
        # right: the ζ plane outside a hole
        c = Point(550, 160)
        @layer (setcolor(MATRIX); box(c, 300, 230, 10, :fill))
        disk(c, 42.0; fill = PORE, stroke = INK, lw = 2.0)
        label(txt("hole"), c; size = 12, color = MUTED)
        contour_circle(c, 82.0)
        label(m("integral.cont f' thin upright(d) zeta = 2 pi upright(i) thin d_(-1)"), Point(550, 296); size = 14)
        label(m("zeta"), c + Point(130, -95); size = 15, color = MUTED)
    end
end

"""
    theory_harmonic_cycle()

A harmonic strain and the stress it produces (left): the stress leads by the
loss angle δ and has |M*| times the amplitude; the same cycle in the plane
(ε, σ) (right), an ellipse whose area is the energy dissipated per cycle.
"""
function theory_harmonic_cycle(; path = "theory/harmonic_cycle", panel::Bool = true)
    δ, gain = 0.5, 1.6
    return sheet(path, 760, 300; panel = panel) do
        # left: the two signals over one period and a half
        o, L, A = Point(40, 150), 330.0, 70.0
        @layer (setcolor(GUIDE); setline(1.0); line(o, o + Point(L + 10, 0), :stroke); line(o + Point(0, -A * 1.4), o + Point(0, A * 1.4), :stroke))
        ts = range(0, 3π; length = 300)
        x(t) = o.x + L * t / (3π)
        ε = [Point(x(t), o.y - A * cos(t)) for t in ts]
        σ = [Point(x(t), o.y - A * cos(t + δ) * gain / 1.4) for t in ts]
        @layer (setcolor(VECTOR); setline(2.2); poly(ε, :stroke))
        @layer (setcolor(CRACK); setline(2.2); poly(σ, :stroke))
        label(m("epsilon(t)"), Point(x(0.15), o.y - A - 16); size = 15, color = VECTOR, halign = :left)
        label(m("sigma(t)"), Point(x(π - δ), o.y + A * gain / 1.4 + 20); size = 15, color = CRACK)
        # the lead of the stress: from its crest to that of the strain
        y = o.y - A - 6
        @layer (
            setcolor(MUTED); setline(1.0); setdash([3, 2]);
            line(Point(x(2π - δ), o.y - A * gain / 1.4), Point(x(2π - δ), y - 14), :stroke);
            line(Point(x(2π), o.y - A), Point(x(2π), y - 14), :stroke)
        )
        arrow_ab(Point(x(2π), y - 10), Point(x(2π - δ), y - 10); color = MUTED, lw = 1.2, head = 6)
        label(m("delta \\/ omega"), Point(x(2π - δ / 2), y - 26); size = 14, color = MUTED)
        label(m("t"), o + Point(L + 16, 4); size = 15, halign = :left)
        # right: the cycle in the plane (ε, σ)
        c, R = Point(580, 150), 95.0
        @layer (setcolor(GUIDE); setline(1.0); line(c + Point(-R - 20, 0), c + Point(R + 20, 0), :stroke); line(c + Point(0, -R - 20), c + Point(0, R + 20), :stroke))
        cyc = [c + Point(R * cos(t), -R * cos(t + δ) * gain / 1.4 * 0.9) for t in range(0, 2π; length = 241)]
        @layer (setcolor(tint(CRACK, 0.75)); poly(cyc, :fill; close = true))
        @layer (setcolor(CRACK); setline(2.0); poly(cyc, :stroke; close = true))
        label(m("epsilon"), c + Point(R + 26, 4); size = 15, halign = :left)
        label(m("sigma"), c + Point(6, -R - 22); size = 15, halign = :left)
        label(m("Delta W = pi M'' epsilon_0^2"), c + Point(0, R + 34); size = 15)
    end
end

"""
    theory_oscillator()

The damped oscillator: a mass ``m`` tied to a wall by a spring ``k`` and a
dashpot ``c`` in parallel, driven by a force ``f(t)``; its displacement ``x(t)``
is counted from the position where the spring is unloaded. The spring and the
dashpot are those of the rheological figures.
"""
function theory_oscillator(; path = "theory/oscillator", panel::Bool = true)
    return sheet(path, 560, 220; panel = panel) do
        xw, x1, x2, y0 = 60.0, 76.0, 300.0, 110.0
        # the wall, hatched on its outer side
        @layer begin
            setcolor(INK); setline(2.2); line(Point(xw, 40), Point(xw, 180), :stroke)
            setline(1.0)
            for y in 46:14:176
                line(Point(xw, y), Point(xw - 12, y + 10), :stroke)
            end
        end
        wire(Point(xw, y0), Point(x1, y0))
        ys = (y0 - 34, y0 + 34)
        parallel_frame(x1, x2, ys; y = y0, lead = 0)
        spring(x1, x2, ys[1]; label = "k")
        dashpot(x1, x2, ys[2]; label = "c", label_above = false)
        # the mass
        wire(Point(x2, y0), Point(x2 + 20, y0))
        mw, mh = 80.0, 70.0
        xm = x2 + 20
        @layer (setcolor(tint(SLATE, 0.8)); rect(xm, y0 - mh / 2, mw, mh, :fill))
        @layer (setcolor(INK); setline(1.8); rect(xm, y0 - mh / 2, mw, mh, :stroke))
        label(m("m"), Point(xm + mw / 2, y0); size = 18)
        # the force
        arrow_ab(Point(xm + mw, y0), Point(xm + mw + 60, y0); color = VECTOR, lw = 2.2, head = 10)
        label(m("f(t)"), Point(xm + mw + 66, y0); size = 16, color = VECTOR, halign = :left)
        # the displacement from the unloaded position (dashed)
        xe = xm - 34
        @layer (setcolor(GUIDE); setline(1.2); setdash([4, 3]); line(Point(xe, y0 - mh / 2 - 26), Point(xe, y0 + mh / 2 + 10), :stroke))
        @layer (setcolor(MUTED); setline(1.0); line(Point(xm, y0 - mh / 2 - 4), Point(xm, y0 - mh / 2 - 26), :stroke))
        arrow_ab(Point(xe, y0 - mh / 2 - 18), Point(xm, y0 - mh / 2 - 18); color = INK, lw = 1.4, head = 7)
        label(m("x(t)"), Point((xe + xm) / 2, y0 - mh / 2 - 26); size = 15, valign = :bottom)
    end
end

# ── Contours of the ω plane: the figures of kramers_kronig.md ──

"The real axis of a panel, from `x₁` to `x₂` at height `y`, with its arrow and the label ``ω``."
function omega_axis(x₁, x₂, y)
    @layer (setcolor(GUIDE); setline(1.2); line(Point(x₁, y), Point(x₂, y), :stroke))
    arrow_head(Point(x₂ - 2, y), Point(1, 0); color = GUIDE, len = 10.0, half = 4.5)
    label(m("RR"), Point(x₂ - 4, y - 10); size = 13, color = MUTED, halign = :right, valign = :bottom)
    return nothing
end

"A pole: a cross in `color` at `p`."
function pole_cross(p::Point; color = CRACK, a = 6.0)
    @layer (setcolor(color); setline(2.4); line(p + Point(-a, -a), p + Point(a, a), :stroke); line(p + Point(-a, a), p + Point(a, -a), :stroke))
    return nothing
end

"""
    theory_kk_causality()

The inverse transform of the compliance of a Kelvin-Zener solid. For ``t < 0``
the factor ``e^{iωt}`` decays below the axis, where ``J^*(iω)`` is holomorphic:
the contour is closed there, encloses nothing, and ``G(t) = 0`` (left). For
``t > 0`` it decays above, the contour encloses the pole ``i/τ_1`` and its
residue gives ``G(t)`` (right).
"""
function theory_kk_causality(; path = "theory/kk_causality", panel::Bool = true)
    return sheet(path, 720, 300; panel = panel) do
        for (x0, below) in ((0.0, true), (360.0, false))
            o, R = Point(x0 + 180, below ? 95 : 205), 115.0
            omega_axis(x0 + 30, x0 + 340, o.y)
            arc = below ? arc_points(o, R, 2π, π; n = 181) : arc_points(o, R, 0.0, π; n = 181)
            seg = [o + Point(-R, 0), o + Point(R, 0)]
            @layer (setcolor(MATRIX); poly([seg; arc], :fill; close = true))
            stroke_path(seg)
            stroke_path(arc)
            arrow_head(o + Point(-R / 2, 0), Point(1, 0))
            arrow_head(o + Point(R / 2, 0), Point(1, 0))
            head_on(arc, 0.5)
            pole = o + Point(0, below ? -48 : -60)
            pole_cross(pole)
            label(m("upright(i) \\/ tau_1"), pole + Point(10, 0); size = 14, color = CRACK, halign = :left)
            label(m("C_R"), on_circle(o, R, below ? -π / 4 : π / 4) + Point(10, below ? 6 : -6); size = 15, color = VECTOR, halign = :left, valign = below ? :top : :bottom)
            label(m("-R"), o + Point(-R, below ? -8 : 8); size = 13, valign = below ? :bottom : :top)
            label(m("R"), o + Point(R, below ? -8 : 8); size = 13, valign = below ? :bottom : :top)
            label(
                below ? m("t < 0 :") * txt(" closed below, nothing inside, ") * m("G(t) = 0") :
                    m("t > 0 :") * txt(" closed above, the pole gives ") * m("G(t)"),
                Point(x0 + 180, below ? 280 : 22); size = 13, color = MUTED
            )
        end
        @layer (setcolor(PANEL_EDGE); setline(1.2); line(Point(360, 20), Point(360, 280), :stroke))
    end
end

"""
    theory_kk_indented()

The contour of the relations of Kramers and Kronig: the real axis, indented
below ``ω`` (and below ``0`` when the compliance has a pole there) by small
half-circles, closed by ``C_R`` in the lower half-plane, where
``\tilde G(ξ)/(ξ-ω)`` is holomorphic.
"""
function theory_kk_indented(; path = "theory/kk_indented", panel::Bool = true)
    return sheet(path, 720, 280; panel = panel) do
        o, R, ε = Point(360, 70), 190.0, 20.0
        omega_axis(130, 600, o.y)
        z0, w = o, o + Point(100, 0)
        segs = [[o + Point(-R, 0), z0 + Point(-ε, 0)], [z0 + Point(ε, 0), w + Point(-ε, 0)], [w + Point(ε, 0), o + Point(R, 0)]]
        dip0 = arc_points(z0, ε, π, 2π; n = 61)
        dipw = arc_points(w, ε, π, 2π; n = 61)
        big = arc_points(o, R, 2π, π; n = 241)
        # the half-disk without the two small half-disks
        @layer (setcolor(MATRIX); poly([segs[1]; dip0; segs[2]; dipw; segs[3]; big[2:(end - 1)]], :fill; close = true))
        foreach(stroke_path, (segs..., dip0, dipw))
        stroke_path(big)
        foreach(sg -> arrow_head(midpoint(sg[1], sg[2]), Point(1, 0)), segs)
        head_on(dip0, 0.5; len = 9.0, half = 4.0)
        head_on(dipw, 0.5; len = 9.0, half = 4.0)
        head_on(big, 0.25)
        pole_cross(z0; a = 5.0)
        label(m("0"), z0 + Point(0, -10); size = 14, color = CRACK, valign = :bottom)
        disk(w, 4.0; fill = CRACK, stroke = nothing)
        label(m("omega"), w + Point(0, -10); size = 15, color = CRACK, valign = :bottom)
        label(m("C_epsilon"), on_circle(w, ε, -π / 4) + Point(6, 6); size = 14, color = VECTOR, halign = :left, valign = :top)
        label(m("C_R"), on_circle(o, R, -π / 4) + Point(8, 4); size = 15, color = VECTOR, halign = :left, valign = :top)
        label(m("-R"), o + Point(-R, -8); size = 13, valign = :bottom)
        label(m("R"), o + Point(R, -8); size = 13, valign = :bottom)
        label(m("tilde(G)(xi) \\/ (xi - omega)") * txt(" holomorphic inside"), o + Point(-30, 100); size = 14)
    end
end

"""
    theory_kk_power_cut()

The function ``(iz)^{n-1}``, ``0 < n < 1``: its cut, where ``iz`` is real and
negative, is the upper imaginary half-axis; it is holomorphic in the lower
half-plane, where the contour is closed, and integrable at ``0``.
"""
function theory_kk_power_cut(; path = "theory/kk_power_cut", panel::Bool = true)
    return sheet(path, 560, 300; panel = panel) do
        o, R, ε = Point(280, 110), 170.0, 18.0
        omega_axis(70, 500, o.y)
        @layer (setcolor(GUIDE); setline(1.0); line(Point(o.x, o.y + R), Point(o.x, o.y), :stroke))
        segs = [[o + Point(-R, 0), o + Point(-ε, 0)], [o + Point(ε, 0), o + Point(R, 0)]]
        dip = arc_points(o, ε, π, 2π; n = 61)
        big = arc_points(o, R, 2π, π; n = 241)
        @layer (setcolor(MATRIX); poly([segs[1]; dip; segs[2]; big[2:(end - 1)]], :fill; close = true))
        foreach(stroke_path, (segs..., dip))
        stroke_path(big)
        head_on(big, 0.25)
        foreach(sg -> arrow_head(midpoint(sg[1], sg[2]), Point(1, 0)), segs)
        head_on(dip, 0.5; len = 9.0, half = 4.0)
        @layer (setcolor(CRACK); setline(2.6); setdash([7, 4]); line(o, Point(o.x, 20), :stroke))
        label(txt("cut: ") * m("upright(i) z <= 0"), Point(o.x + 10, 34); size = 13, color = CRACK, halign = :left)
        disk(o, 3.5; fill = CRACK, stroke = nothing)
        label(m("0"), o + Point(-8, -8); size = 13, color = CRACK, halign = :right, valign = :bottom)
        label(m("(upright(i) z)^(n-1)") * txt(" holomorphic"), o + Point(-20, 80); size = 14)
        label(m("C_R"), on_circle(o, R, -π / 4) + Point(8, 4); size = 15, color = VECTOR, halign = :left, valign = :top)
    end
end

theory_figures() = (
    theory_residue_poles(), theory_gaussian_crack(), theory_conformal_map(), theory_plane_problem(),
    theory_parameter_classes(), theory_radial_problem(),
    theory_holomorphic_map(), theory_affine_ellipses(), theory_contour_stress(), theory_crack_closure(),
    theory_cauchy_residues(), theory_plemelj_arc(), theory_harmonic_cycle(),
    theory_cauchy_formula(), theory_cauchy_integral_sides(), theory_real_axis_contours(),
    theory_unit_circle(), theory_logarithm(), theory_oscillator(),
    theory_kk_causality(), theory_kk_indented(), theory_kk_power_cut(),
)
