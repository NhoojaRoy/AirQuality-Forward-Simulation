from content import C, D

TH = "I · Theory"
EX = "II · Example"
WL = "III · What I learned"
FW = 4.3


def step(title, words, grid, formula, fig, caption, **kw):
    body = [*words, "## On the grid", *grid, "## Formula", *formula]
    kw.setdefault("sz", 1500)
    return C(TH, title, body, fig, caption, fw=FW, **kw)


def ex(title, words, core, comp, fig=None, caption=None, **kw):
    body = ["## Step", *words, "## Core equation", *core, "## Computation", *comp]
    kw.setdefault("sz", 1500)
    if fig:
        kw.setdefault("fw", FW)
    return C(EX, title, body, fig, caption, **kw)


B = lambda *rows: r"\begin{bmatrix}" + r"\\".join("&".join(str(v) for v in r) for r in rows) + r"\end{bmatrix}"

SLIDES = [
    dict(kind="title", title="Discretizing a layer-averaged PM₂.₅ transport model",
         subtitle="How the advection–diffusion equation becomes a finite-volume update on a grid of cells, one step at a time",
         author=["Nhooja Roy", "December 2026"], fig="fv_grid"),

    D("I", "Theory"),

    C(TH, "The equation we discretize", [
        "## Setting",
        r"Let $\overline{C}(x,y,t)$ (µg m⁻³) be the PM₂.₅ concentration averaged over a mixed layer of depth $H$ (m), $\overline{\vec{u}}$ (m s⁻¹) the layer-mean wind, $K$ (m² s⁻¹) the eddy diffusivity, $w_H$ (m s⁻¹) the vertical wind at the lid, $C_{\rm aloft}$ (µg m⁻³) the concentration above it, $E$ (µg m⁻² s⁻¹) the surface emission flux, the PM released per square metre of ground per second, $S$ (µg m⁻³ s⁻¹) a volume source, the PM released per cubic metre of air inside the layer per second, $v_d$ (m s⁻¹) the dry deposition velocity and $k_w$ (s⁻¹) the wet-removal rate.",
        "## The layer equation",
        r"$$\frac{\partial (H\overline{C})}{\partial t}+\nabla\cdot(H\overline{\vec{u}}\,\overline{C})=\nabla\cdot(HK\nabla\overline{C})+w_H^{-}C_{\rm aloft}-w_H^{+}\overline{C}+E+HS-(v_d+Hk_w)\overline{C}",
        r"- storage $=$ advection $+$ turbulent mixing $+$ exchange through the lid $+$ emissions $-$ removal.",
    ], "variables", ["Every quantity that changes the PM in one cell of the layer."]),

    C(TH, "Assumptions of the model, their effects and where they fail", None, None, None,
      table=[["", "Assumption", "Effect on results", "Where it may fail"],
             ["A1", "Well-mixed layer: concentration is uniform from the ground to H", "surface value = layer mean; night-time surface peaks under-estimated; shear dispersion lost", "stable nights, inversions, evening transition"],
             ["A2", "Layer depth H fixed, or ERA5 blh clipped to [H_{min}, H_{max}]", "C ∝ 1/H near sources, so any error in H passes straight into C", "sunrise and sunset, valleys, wrong blh"],
             ["A3", "Layer-mean wind = ERA5 100 m wind on a ~28 km grid", "plumes too fast at night; valley and slope winds missing; direction can be wrong", "Kathmandu valley, Siwalik foothills"],
             ["A4", "Air entering from above carries a prescribed C_{aloft}", "background inflow is set by a guess and the vented PM never returns", "strong sinks from above the mixing layer, extremely high pollution episodes."],
             ["A5", "PM₂.₅ is the only considered composition, we integrate no further chemistry.", "secondary sulfate, nitrate and organics missing", "winter haze episodes, and variance in diffusion rates given chemistry"],
             ["A6", "Linear removal with prescribed v_{d} and wet law", "particle lifetime uncertain by a factor of several", "forests, rain events"],
             ["A7", "First-order upwind fluxes, forward Euler in time", "numerical diffusion ≈ |u|h(1−ν)/2 exceeds K: peaks smeared and lowered", "sharp plumes, near sources"],
             ["A8", "Emissions mix instantly over a whole cell (h²H)", "near-source peaks diluted to a cell mean", "Height variating mixing rates due to changes in column pressure"]],
      widths=[0.5, 4.0, 4.3, 3.4], tsz=14),

    step("Step 0 · Setting up the discrete grid",
         ["Cut the domain into square cells. Each cell holds one number, its mean concentration. Winds are stored on the faces between cells, because that is where air crosses from one cell to the next."],
         [r"Let $\mathbf{C}\in\mathbb{R}^{n_y\times n_x}$ hold the cell concentrations (row $j=0$ is south), $\mathbf{U}\in\mathbb{R}^{n_y\times(n_x+1)}$ the winds on vertical ($x$-) faces, $\mathbf{V}\in\mathbb{R}^{(n_y+1)\times n_x}$ the winds on horizontal ($y$-) faces, and $V_{j,i}$ the volume of cell $(j,i)$."],
         [r"$$V_{j,i}=h^2H_{j,i}"],
         "d_grid", ["The 2 × 2 grid worked through in Section II. Concentrations in µg m⁻³ at cell centres; winds in m s⁻¹ on faces."]),

    step("Step 1 · How much air crosses a face",
         [r"A face is a wall $h$ wide and $H$ tall. A wind $U$ pushes $U\,h\,H$ cubic metres of air through it every second. This volume rate, not the wind alone, sets how much PM is carried."],
         [r"Let $\mathbf{H}^x$ hold the depth at each $x$-face (the mean of the two neighbouring cells) and $\odot$ denote entry-by-entry multiplication. $\mathbf{Q}^x$ has the shape of $\mathbf{U}$; $\mathbf{Q}^y$ the shape of $\mathbf{V}$; units m³ s⁻¹."],
         [r"$$\mathbf{Q}^x=h\,\mathbf{H}^x\odot\mathbf{U},\qquad\mathbf{Q}^y=h\,\mathbf{H}^y\odot\mathbf{V}",
          "Operation: multiply every face wind by the area of its face."],
         "d_face", [r"The face being computed (red) is the wall shared by cells $L$ and $R$. All air moving from $L$ to $R$ passes through it."]),

    step("Step 2 · PM carried by the wind: upwind flux",
         ["Air crossing a face carries the PM of the cell it is leaving. So each face takes the concentration of its upwind (donor) cell and multiplies it by the volume rate."],
         [r"Let $C_L$, $C_R$ be the cells west and east (or south and north) of a face, $Q^{+}=\max(Q,0)$ and $Q^{-}=\max(-Q,0)$. $\mathbf{F}^x_{\rm adv}$ has one entry per $x$-face, in µg s⁻¹, positive towards east."],
         [r"$$F_{j,i+\frac12}=Q^{+}_{j,i+\frac12}\,C_{j,i}-Q^{-}_{j,i+\frac12}\,C_{j,i+1}",
          r"Operation: for every face, check the sign of $Q$, pick the donor's concentration, multiply. At an open edge the donor for inflow is $C_{\rm in}$."],
         "d_upwind", ["Two cases for the same face (red). The donor cell (hatched) is always on the side the arrow comes from."]),

    step("Step 3 · PM spread by turbulence: diffusive flux",
         ["Eddies smaller than a cell move PM from the dirtier side of a face to the cleaner side, in proportion to the difference. The two half-cells act like resistors in series."],
         [r"Let $K_L$, $K_R$ be the diffusivities of the two cells and $G$ the face conductance (m³ s⁻¹): diffusivity × face area ÷ distance between cell centres $=K_{\rm face}\,hH/h$."],
         [r"$$K_{\rm face}=\frac{2K_LK_R}{K_L+K_R},\qquad G=K_{\rm face}H,\qquad F_{j,i+\frac12}=G\,(C_{j,i}-C_{j,i+1})",
          r"Operation: for every interior face, take the difference of the two cell values and scale it by $G$. The harmonic mean means a cell with $K=0$ blocks the face."],
         "d_diff", ["The concentration profile across the face (red) has a kink where the two half-cells meet. The flux always points from high to low."]),

    step("Step 4 · Air through the top of a cell",
         [r"The layer cannot stretch during a step. If more air leaves a cell sideways than enters, the shortfall sinks in from above with $C_{\rm aloft}$. If more enters, the surplus rises out and takes the cell's own PM."],
         [r"Let $\delta_{j,i}$ be the net sideways outflow of cell $(j,i)$ (m³ s⁻¹) and $T_{j,i}$ the PM gained through the top (µg s⁻¹)."],
         [r"$$\delta_{j,i}=Q_{\rm E}-Q_{\rm W}+Q_{\rm N}-Q_{\rm S},\qquad T_{j,i}=\delta^{+}_{j,i}\,C_{\rm aloft}-\delta^{-}_{j,i}\,C_{j,i}"],
         "d_top", ["Left: more air leaves than enters, so air sinks in from above. Right: more enters than leaves, so the surplus rises out."]),

    step("Step 5 · Net inflow of every cell",
         ["For each cell, net advection + diffusion is essentially what enters through its west and south faces minus what leaves through its east and north faces."],
         [r"Let $\mathbf{F}^x=\mathbf{F}^x_{\rm adv}+\mathbf{F}^x_{\rm dif}$ (and $\mathbf{F}^y$). Let $\mathbf{F}^x_{\rm W}$ be $\mathbf{F}^x$ without its last column (each cell's west face) and $\mathbf{F}^x_{\rm E}$ without its first column (each cell's east face); the same with rows for $y$."],
         [r"$$\mathbf{N}=\mathbf{F}^x_{\rm W}-\mathbf{F}^x_{\rm E}+\mathbf{F}^y_{\rm S}-\mathbf{F}^y_{\rm N}"],
         "d_net", ["Black faces bring PM in (+), red faces send it out (−). The red east face reappears with the opposite sign in the neighbour."]),

    step("Step 6 · How long of a step is safe",
         [r"In one step a cell must not lose more PM than it holds. Adding every route out of the cell, is the rate that limits the step. To handle this, the code sets strictest cell $\Delta t$, and the time to the next output is split into equal steps to keep the steps stable."],
         [r"Let $A^{\rm out}$ be the volume leaving a cell per second (faces and top), $G^{\rm sum}$ the sum of its face conductances, $r$ the fraction of its mass that can leave per second, $\sigma\in(0,1]$ a safety factor and $\tau$ the time to the next output."],
         [r"$$r_{j,i}=\frac{A^{\rm out}_{j,i}+G^{\rm sum}_{j,i}}{V_{j,i}},\qquad\Delta t_{\rm allow}=\frac{\sigma}{\max_{j,i} r_{j,i}},\qquad\Delta t=\frac{\tau}{\lceil\tau/\min(\Delta t_{\rm req},\Delta t_{\rm allow})\rceil}",
          "Operation: one rate per cell, take the largest, invert it."],
         "d_dt", ["All the ways PM can leave one cell in a step: out through any face the wind blows out of, up through the top, and by diffusion."]),

    step("Step 7 · Update every cell: the new concentrations",
         [r"This is where the concentration is computed: new mass = old mass + $\Delta t$ × (net face inflow + top + emissions) divided by volume."],
         [r"Let $\mathbf{N}$ (µg s⁻¹) be the net face inflow (Step 5) and $\mathbf{T}$ (µg s⁻¹) the top exchange (Step 4) and let $\mathbf{E}$ (µg s⁻¹) hold the PM emitted into each cell per second, then the surface flux times the cell area plus any volume source times the cell volume, $E_{j,i}=h^2E+h^2H\,S$.",
          r"Here $E$ (µg m⁻² s⁻¹) is the surface emission flux, and $S$ (µg m⁻³ s⁻¹) a volume source. $V=h^2H$ (m³) the cell volume, and $\mathbf{C}$, $\mathbf{C}^{*}$ (µg m⁻³) are the concentrations before and after the update."],
         [r"$$\mathbf{C}^{*}=\mathbf{C}+\frac{\Delta t}{V}\left(\mathbf{N}+\mathbf{T}+\mathbf{E}\right)"],
         "d_stencil", ["The new SE value drawn on the grid: the weights on SW, SE and NE. NW shares no face with SE, so its weight is 0."]),

    step("Step 8 · Removal, then the change of layer depth",
         [r"Removal takes a fixed fraction of the PM each second, so it is solved exactly as exponential decay: never negative, never limiting $\Delta t$. Then, if $H$ changed, air left above a falling lid is stored in a residual layer and taken back first when the lid rises."],
         [r"Let $k=v_d/H+k_w$ (s⁻¹) be the loss rate per cell, $\Delta^{+}=\max(H^{n+1}-H^n,0)$ and $\Delta^{-}=\max(H^n-H^{n+1},0)$, how much the layer grew or shrank, $R$ (µg m⁻²), $D$ the stored mass and depth of the residual layer, $\theta=\min(\Delta^{+},D)$ the part of the growth refilled from it, and $m'$ (µg m⁻²) the PM in the column after the depth change."],
         [r"$$\mathbf{C}^{**}=\mathbf{C}^{*}\odot e^{-\mathbf{k}\Delta t}",
          r"$$m'=C^{**}(H^n-\Delta^{-})+\frac{R}{D}\theta+C_{\rm aloft}(\Delta^{+}-\theta),\qquad C^{n+1}=\frac{m'}{H^{n+1}}",
          r"- $e^{-k\Delta t}$: fraction of PM surviving removal over the step, the exact solution of $dC/dt=-kC$.",
          r"- $C^{\ast\ast}(H^n-\Delta^{-})$: PM that stays in the layer. A falling lid leaves the top $\Delta^{-}$ metres in the residual layer: $R$ gains $C^{\ast\ast}\Delta^{-}$ and $D$ gains $\Delta^{-}$.",
          r"- $\frac{R}{D}\theta$: a rising lid first takes back $\theta$ metres of stored air at its mean concentration $R/D$.",
          r"- $C_{\rm aloft}(\Delta^{+}-\theta)$: growth beyond the stored depth takes in air from above.",
          r"- $m'/H^{n+1}$: the column's PM spread over the new depth."],
         "entrain", ["The day's deep layer collapses at dusk. Air left above the new lid (hatched) is stored and re-entrained next morning, before any aloft air (red)."], sz=1300),

    step("Step 9 · Check that no mass went missing",
         ["Every interior face flux was subtracted from one cell and added to its neighbour, so all of them cancel in the total. The domain's mass can change only through its edges, its top and its sources and sinks."],
         [r"Let $M^n=\sum_{j,i}V_{j,i}C^n_{j,i}$ be the total mass, $B_{\rm edge}$ the net edge inflow, $T_{\rm tot}$ and $E_{\rm tot}$ the summed top exchange and emissions (µg s⁻¹), and $L_{\rm dry}$, $L_{\rm wet}$ the mass removed."],
         [r"$$\text{residual}=M^{n+1}-M^{n}-\Delta t\left(B_{\rm edge}+T_{\rm tot}+E_{\rm tot}\right)+L_{\rm dry}+L_{\rm wet}\approx0"],
         "telescoping", ["Summed along a row, each interior face flux enters one cell and leaves the next. Only the edge fluxes (red) survive."]),

    D("II", "Example", "One full time step on a 2 × 2 grid. Each slide states the step, its core equation, and the computation in matrix form, with nothing skipped."),

    ex("Example · Step 0 · The data on the grid",
       [r"Write every input as a matrix in the layout of Step 0. Row $j=0$ is south, so each matrix is the map upside down."],
       [r"$$V_{j,i}=h^2H_{j,i}"],
       [rf"$$\mathbf{{C}}={B([50, 30], [20, 10])},\quad\mathbf{{U}}={B([2, 3, 1], [1, 2, 2])},\quad\mathbf{{V}}={B([0, 0], [1, -1], [0, 0])}",
        rf"$$\mathbf{{C}}={B([r'C_{0,0}', r'C_{0,1}'], [r'C_{1,0}', r'C_{1,1}'])}={B([r'C_{\rm SW}', r'C_{\rm SE}'], [r'C_{\rm NW}', r'C_{\rm NE}'])},\qquad V=1000^2\cdot500=5\times10^8\ \text{{m}}^3",
        r"~ Fixed values: $h=1000$ m and $H=500$ m in every cell, $K=300$ m² s⁻¹, $C_{\rm in}=40$ at the open west edge, $C_{\rm aloft}=15$ µg m⁻³, $E_{\rm NE}=5\times10^6$ µg s⁻¹, $v_d=1.5\times10^{-3}$ m s⁻¹, $k_w=0$, $\sigma=0.9$, $\Delta t_{\rm req}=\tau=300$ s. South and north edges closed; east edge open."],
       "d_grid", ["Concentrations in µg m⁻³ at cell centres; winds in m s⁻¹ on faces. Air at 40 µg m⁻³ enters from the west."]),

    ex("Example · Step 1 · Volume rate through every face",
       [r"Find the depth of every face, then multiply each face wind by its face area $h\,H_{\rm face}$. Edge faces take the depth of their one cell."],
       [r"$$H^x_{j,i+\frac12}=\tfrac12\left(H_{j,i}+H_{j,i+1}\right),\qquad\mathbf{Q}^x=h\,\mathbf{H}^x\odot\mathbf{U},\qquad\mathbf{Q}^y=h\,\mathbf{H}^y\odot\mathbf{V}"],
       [rf"$$\mathbf{{H}}^x={B([500, r'\tfrac12(500+500)', 500], [500, r'\tfrac12(500+500)', 500])}={B([500] * 3, [500] * 3)},\qquad\mathbf{{H}}^y={B([500, 500], [r'\tfrac12(500+500)', r'\tfrac12(500+500)'], [500, 500])}={B([500] * 2, [500] * 2, [500] * 2)}",
        rf"$$\mathbf{{Q}}^x=1000{B([500] * 3, [500] * 3)}\odot{B([2, 3, 1], [1, 2, 2])}=5\times10^5{B([2, 3, 1], [1, 2, 2])}=10^5{B([10, 15, 5], [5, 10, 10])}",
        rf"$$\mathbf{{Q}}^y=1000{B([500] * 2, [500] * 2, [500] * 2)}\odot{B([0, 0], [1, -1], [0, 0])}=5\times10^5{B([0, 0], [1, -1], [0, 0])}=10^5{B([0, 0], [5, -5], [0, 0])}",
        "~ Units m³ s⁻¹. Positive: towards east ($x$) or north ($y$). The −5 is air moving south from NE into SE."]),

    ex("Example · Step 2 · Upwind flux on the x-faces",
       [r"Split each $Q$ by sign. Take the cell on each side of every face. At the open west edge the cell outside is the inflow value $C_{\rm in}=40$. Multiply entry by entry."],
       [r"$$\mathbf{F}^x_{\rm adv}=\mathbf{Q}^{x+}\odot\mathbf{C}^x_L-\mathbf{Q}^{x-}\odot\mathbf{C}^x_R,\qquad Q^{\pm}=\max(\pm Q,0)"],
       [rf"$$\mathbf{{Q}}^{{x+}}=10^5{B([10, 15, 5], [5, 10, 10])},\quad\mathbf{{Q}}^{{x-}}={B([0, 0, 0], [0, 0, 0])},\quad\mathbf{{C}}^x_L={B([40, 50, 30], [40, 20, 10])},\quad\mathbf{{C}}^x_R={B([50, 30, 0], [20, 10, 0])}",
        r"~ $\mathbf{C}^x_L$: the cell west of each face. $\mathbf{C}^x_R$: the cell east of it. Every $Q^x$ is positive, so $\mathbf{Q}^{x-}=\mathbf{0}$ and $\mathbf{C}^x_R$ is never used (its east-edge entry is written 0).",
        rf"$$\mathbf{{F}}^x_{{\rm adv}}=10^5{B([r'10\cdot40', r'15\cdot50', r'5\cdot30'], [r'5\cdot40', r'10\cdot20', r'10\cdot10'])}-\mathbf{{0}}=10^5{B([400, 750, 150], [200, 200, 100])}\ \mu\text{{g s}}^{{-1}}",
        "~ Middle entry, south row: 15 × 10⁵ m³ s⁻¹ of air leaves SW (50 µg m⁻³) for SE, carrying 75 g of PM₂.₅ per second."]),

    ex("Example · Step 2 · Upwind flux on the y-faces",
       [r"Same operation on the horizontal faces. The donor is the cell south of the face when $Q>0$ and the cell north of it when $Q<0$."],
       [r"$$\mathbf{F}^y_{\rm adv}=\mathbf{Q}^{y+}\odot\mathbf{C}^y_S-\mathbf{Q}^{y-}\odot\mathbf{C}^y_N"],
       [rf"$$\mathbf{{Q}}^{{y+}}=10^5{B([0, 0], [5, 0], [0, 0])},\quad\mathbf{{Q}}^{{y-}}=10^5{B([0, 0], [0, 5], [0, 0])},\quad\mathbf{{C}}^y_S={B([0, 0], [50, 30], [0, 0])},\quad\mathbf{{C}}^y_N={B([0, 0], [20, 10], [0, 0])}",
        r"~ $\mathbf{C}^y_S$, $\mathbf{C}^y_N$: the cell south and north of each face. The south and north edges are closed ($Q=0$), so their entries are never used (written 0).",
        rf"$$\mathbf{{F}}^y_{{\rm adv}}=10^5{B([0, 0], [r'5\cdot50', r'0\cdot30'], [0, 0])}-10^5{B([0, 0], [r'0\cdot20', r'5\cdot10'], [0, 0])}=10^5{B([0, 0], [250, -50], [0, 0])}\ \mu\text{{g s}}^{{-1}}",
        "~ The −50: air moves south from NE (10 µg m⁻³) into SE, so NE is the donor and the flux points south."]),

    ex("Example · Step 3 · Diffusive flux on the interior faces",
       [r"Harmonic-mean $K$ on each interior face, times the face depth, gives the conductance $G$. Multiply by the difference across the face. The edge faces carry no diffusive flux in this example."],
       [r"$$K_{\rm face}=\frac{2K_LK_R}{K_L+K_R},\qquad\mathbf{G}^x=\mathbf{K}^x_{\rm face}\odot\mathbf{H}^x,\qquad\mathbf{F}^x_{\rm dif}=\mathbf{G}^x\odot(\mathbf{C}^x_L-\mathbf{C}^x_R)"],
       [r"$$K_{\rm face}=\frac{2\cdot300\cdot300}{300+300}=300\ \text{m}^2\text{s}^{-1},\qquad G=300\cdot500=1.5\times10^5\ \text{m}^3\text{s}^{-1}",
        rf"$$\mathbf{{G}}^x=10^5{B([0, 1.5, 0], [0, 1.5, 0])},\qquad\mathbf{{G}}^y=10^5{B([0, 0], [1.5, 1.5], [0, 0])}",
        rf"$$\mathbf{{F}}^x_{{\rm dif}}=10^5{B([0, '1.5(50-30)', 0], [0, '1.5(20-10)', 0])}=10^5{B([0, 30, 0], [0, 15, 0])}",
        rf"$$\mathbf{{F}}^y_{{\rm dif}}=\mathbf{{G}}^y\odot(\mathbf{{C}}^y_S-\mathbf{{C}}^y_N)=10^5{B([0, 0], ['1.5(50-20)', '1.5(30-10)'], [0, 0])}=10^5{B([0, 0], [45, 30], [0, 0])}\ \mu\text{{g s}}^{{-1}}"]),

    ex("Example · Step 4 · Air through the top of each cell",
       [r"Shifted copies of $\mathbf{Q}$ give each cell its four faces: $\mathbf{Q}^x_{\rm E}$ drops the first column of $\mathbf{Q}^x$, $\mathbf{Q}^x_{\rm W}$ the last; $\mathbf{Q}^y_{\rm N}$ drops the first row of $\mathbf{Q}^y$, $\mathbf{Q}^y_{\rm S}$ the last."],
       [r"$$\boldsymbol{\delta}=\mathbf{Q}^x_{\rm E}-\mathbf{Q}^x_{\rm W}+\mathbf{Q}^y_{\rm N}-\mathbf{Q}^y_{\rm S},\qquad\mathbf{T}=C_{\rm aloft}\,\boldsymbol{\delta}^{+}-\boldsymbol{\delta}^{-}\odot\mathbf{C}"],
       [rf"$$\boldsymbol{{\delta}}=10^5\left({B([15, 5], [10, 10])}-{B([10, 15], [5, 10])}+{B([5, -5], [0, 0])}-{B([0, 0], [5, -5])}\right)=10^5{B([10, -15], [0, 5])}",
        rf"$$\boldsymbol{{\delta}}^{{+}}=10^5{B([10, 0], [0, 5])},\qquad\boldsymbol{{\delta}}^{{-}}=10^5{B([0, 15], [0, 0])}",
        rf"$$\mathbf{{T}}=15\cdot10^5{B([10, 0], [0, 5])}-10^5{B([0, 15], [0, 0])}\odot{B([50, 30], [20, 10])}",
        rf"$$=10^5{B([150, 0], [0, 75])}-10^5{B([0, 450], [0, 0])}=10^5{B([150, -450], [0, 75])}\ \mu\text{{g s}}^{{-1}}",
        "~ SW and NE lose more air sideways than they gain, so air at 15 µg m⁻³ sinks in. SE gains 15 × 10⁵ m³ s⁻¹ more than it loses and vents it at its own 30 µg m⁻³."]),

    ex("Example · Step 5 · Net inflow of every cell",
       ["Add the advective and diffusive fluxes face by face. Then, for each cell, west face minus east face plus south face minus north face, using shifted copies of the flux matrices."],
       [r"$$\mathbf{F}^x=\mathbf{F}^x_{\rm adv}+\mathbf{F}^x_{\rm dif},\qquad\mathbf{F}^y=\mathbf{F}^y_{\rm adv}+\mathbf{F}^y_{\rm dif},\qquad\mathbf{N}=\mathbf{F}^x_{\rm W}-\mathbf{F}^x_{\rm E}+\mathbf{F}^y_{\rm S}-\mathbf{F}^y_{\rm N}"],
       [rf"$$\mathbf{{F}}^x=10^5\left({B([400, 750, 150], [200, 200, 100])}+{B([0, 30, 0], [0, 15, 0])}\right)=10^5{B([400, 780, 150], [200, 215, 100])}",
        rf"$$\mathbf{{F}}^y=10^5\left({B([0, 0], [250, -50], [0, 0])}+{B([0, 0], [45, 30], [0, 0])}\right)=10^5{B([0, 0], [295, -20], [0, 0])}",
        rf"$$\mathbf{{N}}=10^5\left({B([400, 780], [200, 215])}-{B([780, 150], [215, 100])}+{B([0, 0], [295, -20])}-{B([295, -20], [0, 0])}\right)",
        rf"$$=10^5\left({B([-380, 630], [-15, 115])}+{B([-295, 20], [295, -20])}\right)=10^5{B([-675, 650], [280, 95])}\ \mu\text{{g s}}^{{-1}}"]),

    ex("Example · Step 6 · The safe time step",
       [r"For each cell add every outgoing volume rate (faces the wind leaves through, plus air vented through the top) and its conductances, divide by the volume, take the largest, invert."],
       [r"$$\mathbf{A}^{\rm out}=\mathbf{Q}^{x+}_{\rm E}+\mathbf{Q}^{x-}_{\rm W}+\mathbf{Q}^{y+}_{\rm N}+\mathbf{Q}^{y-}_{\rm S}+\boldsymbol{\delta}^{-},\qquad\mathbf{G}^{\rm sum}=\mathbf{G}^x_{\rm W}+\mathbf{G}^x_{\rm E}+\mathbf{G}^y_{\rm S}+\mathbf{G}^y_{\rm N}",
        r"$$\mathbf{r}=\frac{\mathbf{A}^{\rm out}+\mathbf{G}^{\rm sum}}{V},\qquad\Delta t_{\rm allow}=\frac{\sigma}{\max r_{j,i}},\qquad\Delta t=\frac{\tau}{\lceil\tau/\min(\Delta t_{\rm req},\Delta t_{\rm allow})\rceil}"],
       [rf"$$\mathbf{{A}}^{{\rm out}}=10^5\left({B([15, 5], [10, 10])}+{B([0, 0], [0, 0])}+{B([5, 0], [0, 0])}+{B([0, 0], [0, 5])}+{B([0, 15], [0, 0])}\right)=10^5{B([20, 20], [10, 15])}",
        rf"$$\mathbf{{G}}^{{\rm sum}}=10^5\left({B([0, 1.5], [0, 1.5])}+{B([1.5, 0], [1.5, 0])}+{B([0, 0], [1.5, 1.5])}+{B([1.5, 1.5], [0, 0])}\right)=10^5{B([3, 3], [3, 3])}",
        rf"$$\mathbf{{r}}=\frac{{10^5}}{{5\times10^8}}{B([23, 23], [13, 18])}={B([0.0046, 0.0046], [0.0026, 0.0036])}\ \text{{s}}^{{-1}}",
        r"$$\Delta t_{\rm allow}=\frac{0.9}{0.0046}=195.7\ \text{s},\qquad\Delta t=\frac{300}{\lceil300/\min(300,\,195.7)\rceil}=\frac{300}{\lceil1.53\rceil}=\frac{300}{2}=150\ \text{s}"]),

    ex("Example · Step 7 · The new concentrations",
       [r"Add the net face inflow $\mathbf{N}$ (Step 5), the top exchange $\mathbf{T}$ (Step 4) and the emissions $\mathbf{E}$; scale by $\Delta t/V$; add to the old concentrations. $\mathbf{E}$ holds the PM emitted into each cell per second (µg s⁻¹). Only NE emits, $E_{\rm NE}=5\times10^6=50\times10^5$ µg s⁻¹, so $\mathbf{E}=10^5\begin{bmatrix}0&0\\0&50\end{bmatrix}$."],
       [r"$$\mathbf{C}^{*}=\mathbf{C}+\frac{\Delta t}{V}\left(\mathbf{N}+\mathbf{T}+\mathbf{E}\right),\qquad\frac{\Delta t}{V}=\frac{150}{5\times10^8}=3\times10^{-7}\ \text{s m}^{-3}"],
       [rf"$$\mathbf{{N}}+\mathbf{{T}}+\mathbf{{E}}=10^5\left({B([-675, 650], [280, 95])}+{B([150, -450], [0, 75])}+{B([0, 0], [0, 50])}\right)=10^5{B([-525, 200], [280, 220])}",
        rf"$$\frac{{\Delta t}}{{V}}(\mathbf{{N}}+\mathbf{{T}}+\mathbf{{E}})=3\times10^{{-7}}\cdot10^5{B([-525, 200], [280, 220])}=0.03{B([-525, 200], [280, 220])}={B([-15.75, 6], [8.4, 6.6])}",
        rf"$$\mathbf{{C}}^{{*}}={B([50, 30], [20, 10])}+{B([-15.75, 6], [8.4, 6.6])}={B(['34.25', '36.00'], ['28.40', '16.60'])}\ \mu\text{{g m}}^{{-3}}"]),

    ex("Example · Step 8 · Removal, then the change of layer depth",
       [r"Multiply every cell by its decay factor. Then apply the depth change; here $H$ does not change and the residual layer is empty ($R=D=0$), so the update leaves $\mathbf{C}^{**}$ as it is."],
       [r"$$\mathbf{C}^{**}=\mathbf{C}^{*}\odot e^{-\mathbf{k}\Delta t},\qquad k=\frac{v_d}{H}+k_w",
        r"$$m'=C^{**}(H^n-\Delta^{-})+\frac{R}{D}\theta+C_{\rm aloft}(\Delta^{+}-\theta),\qquad C^{n+1}=\frac{m'}{H^{n+1}}"],
       [r"$$k=\frac{1.5\times10^{-3}}{500}+0=3\times10^{-6}\ \text{s}^{-1},\qquad e^{-k\Delta t}=e^{-3\times10^{-6}\cdot150}=e^{-4.5\times10^{-4}}=0.99955",
        rf"$$\mathbf{{C}}^{{**}}=0.99955{B(['34.25', '36.00'], ['28.40', '16.60'])}={B([34.235, 35.984], [28.387, 16.593])}\ \mu\text{{g m}}^{{-3}}",
        r"$$L_{\rm dry}=V\sum_{j,i}\left(C^{*}_{j,i}-C^{**}_{j,i}\right)=5\times10^8\cdot115.25\cdot(1-0.99955)=2.593\times10^7\ \mu\text{g}",
        rf"$$H^{{n+1}}=H^n=500\ \Rightarrow\ \Delta^{{-}}=\Delta^{{+}}=\theta=0:\qquad m'=500\,\mathbf{{C}}^{{**}},\qquad\mathbf{{C}}^{{n+1}}=\frac{{500\,\mathbf{{C}}^{{**}}}}{{500}}=\mathbf{{C}}^{{**}}"]),

    ex("Example · Step 9 · Check that no mass went missing",
       [r"Total mass before and after, against everything that crossed the domain's edges and top, entered as emissions, or was removed."],
       [r"$$\text{residual}=M^{n+1}-M^{n}-\Delta t\left(B_{\rm edge}+T_{\rm tot}+E_{\rm tot}\right)+L_{\rm dry}+L_{\rm wet}"],
       [r"$$M^{n}=V\sum_{j,i}C_{j,i}=5\times10^8\,(50+30+20+10)=5.5\times10^{10}\ \mu\text{g}",
        r"$$M^{n+1}=V\sum_{j,i}C^{**}_{j,i}=5\times10^8\cdot115.25-L_{\rm dry}=5.7625\times10^{10}-L_{\rm dry}",
        r"$$B_{\rm edge}=\left(F^x_{0,0}+F^x_{1,0}\right)-\left(F^x_{0,2}+F^x_{1,2}\right)=(400+200-150-100)\times10^5=3.5\times10^7\ \mu\text{g s}^{-1}",
        r"$$T_{\rm tot}=\textstyle\sum_{j,i}T_{j,i}=(150-450+0+75)\times10^5=-2.25\times10^7,\qquad E_{\rm tot}=5\times10^6,\qquad L_{\rm wet}=0",
        r"$$\text{residual}=\left(5.7625\times10^{10}-L_{\rm dry}\right)-5.5\times10^{10}-150\,(3.5-2.25+0.5)\times10^7+L_{\rm dry}=2.625\times10^9-2.625\times10^9=0",
        r"~ Cross-check: the entries of $\mathbf{N}$ sum to $(-675+650+280+95)\times10^5=350\times10^5=B_{\rm edge}$. Every interior face flux cancelled."]),

    D("III", "What I learned"),

    C(WL, "What I learned", [
        "- **Atmospheric dynamics of PM transport:** how PM₂.₅ is carried by the wind, mixed by turbulence, vented and re-entrained through a boundary layer that rises by day and collapses at night, and removed by deposition and rain; why the mixing depth controls concentrations, $C\propto1/H$.",
        r"- **Differential equations, building on multivariable calculus:** gradients, directional derivatives, the divergence theorem and the Leibniz rule take the advection–diffusion PDE to a layer-averaged equation, and then to a mass balance for every cell.",
        "- **Finite volumes:** tracking the mass in each cell and the fluxes through its faces, so mass is conserved exactly; winds stored on the faces of a staggered grid.",
        r"- **Euler time steps for systems of differential equations:** advancing $d\vec{c}/dt=\vec{f}(\vec{c})$ one step at a time, first-order accuracy, and solving parts exactly where possible (exponential decay) by operator splitting.",
        "- **Numerical stability:** a cell must not lose more than it holds in one step (the CFL-type limit), positivity of the update, numerical diffusion of upwinding, and an adaptive step set by the strictest cell.",
        "- **Linearity:** when the update is linear it is one matrix applied to the grid; it can be analysed, vectorised and scaled to large grids, and sources can be added up one by one.",
        "- **Tools:** tried PhiFlow and SymPy; worked with digital elevation models (SRTM) for the first time; ERA5 reanalysis through the Copernicus CDS, NetCDF and Zarr data.",
        "- **Models and data:** stating assumptions and where they fail before trusting output; a mass budget that closes checks the bookkeeping, not the physics; placeholder inputs set the answer until real data replace them.",
        "- **Climate economics, a side study for fun:** integrated assessment models (IAMs) such as DICE, FUND and PAGE; next semester I plan to explore the game dynamics of climate action and inaction.",
    ], None, None, sz=1500),

    C(WL, "Future explorations", [
        r"- **Multiple layers** (relax A1): stack layers $\ell=1,\dots,L$ coupled by vertical mixing, $\frac{K_z}{\Delta z}(C_{\ell+1}-C_\ell)$, to keep night-time surface peaks.",
        r"- **Second-order fluxes with a limiter** (reduce A8): $C_f=C_L+\tfrac12\psi(r_f)(C_R-C_L)$ with the van Leer limiter keeps positivity and removes most numerical diffusion.",
        "- **Finer wind** (A3): dynamical downscaling with a regional weather model (for example WRF at 1–3 km) to resolve valley and slope winds and get its own boundary-layer height.",
        r"- **Realistic inflow and air aloft** (A4, A7): time-varying $C_{\rm in}(t)$ and $C_{\rm aloft}(t)$ from the CAMS reanalysis.",
        "- **Secondary aerosol** (A5): a production term, or a CAMS-based secondary fraction.",
        "- **Emission inventory**: replace synthetic kilns, traffic and burning with measured or inventory-based rates.",
        r"- **Evaluation against monitors**: score hourly PM₂.₅ at stations under a frozen protocol (calibration days separate from held-out days), and calibrate $H_{\min}$, $v_d$ and emission scales only on calibration days.",
    ], None, None, sz=1600),
]
