import os
import numpy as np
import pandas as pd
import pyvista as pv
from scipy.spatial import cKDTree


# =========================================================
# SHARED HELPERS (planes, camera, colour bar)
# =========================================================

# NEMOS rooms are y-up: gravity is (0 -9.81 0) in constant/g. Every slice
# plane is shown from the side that keeps the room upright:
#   "xy"  vertical plane at constant z, seen from +z      -> x right, y up
#   "yz"  vertical plane at constant x, seen from -x      -> z right, y up
#   "xz"  horizontal plane at constant y, seen from above -> x right, z down
# Each entry is (direction the camera looks from, axis pointing up on screen).
_VIEWS = {
    "xy": ((0, 0, 1), (0, 1, 0)),
    "yz": ((-1, 0, 0), (0, 1, 0)),
    "xz": ((0, 1, 0), (0, 0, -1)),
}

# Axis normal to each plane: 0 = x, 1 = y, 2 = z.
_NORMAL_AXIS = {"xy": 2, "xz": 1, "yz": 0}

# Size of the PNGs written off-screen.
_WINDOW_SIZE = (2400, 1800)

# Point order that turns an inside-out linear cell the right way round.
_REORIENT = {
    pv.CellType.TETRA: [0, 2, 1, 3],
    pv.CellType.PYRAMID: [0, 3, 2, 1, 4],
    pv.CellType.WEDGE: [0, 2, 1, 3, 5, 4],
    pv.CellType.HEXAHEDRON: [0, 3, 2, 1, 4, 7, 6, 5],
}


def _set_camera(plotter, plane):

    position, view_up = _VIEWS[plane]
    plotter.view_vector(position, viewup=view_up)


def _scalar_bar_args(low=None, high=None):
    """Colour-bar settings; labels get enough digits to stay distinct."""

    digits = 4

    if low is not None and high is not None and np.isfinite([low, high]).all():

        span = abs(high - low)
        largest = max(abs(low), abs(high))

        if span > 0 and largest > 0:
            digits = int(np.clip(np.ceil(np.log10(largest / span)) + 3, 4, 10))

    return dict(
        title_font_size=25,
        vertical=True,
        position_x=0.88,
        position_y=0.15,
        height=0.7,
        label_font_size=20,
        shadow=True,
        n_labels=10,
        fmt=f"%.{digits}g",
    )


def _value_range(values, clim=None):
    """(low, high) shown by the colour bar: clim, or the finite data range."""

    if clim is not None:
        return clim

    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]

    if values.size == 0:
        return None, None

    return values.min(), values.max()


def _cell_offsets(mesh):

    offsets = getattr(mesh, "cell_offsets", None)

    if offsets is None:  # older pyvista
        offsets = mesh.offset

    return np.asarray(offsets)


def _cell_quality(mesh, measurement):
    """Per-cell values of a quality measure; NaN where it does not apply."""

    if hasattr(mesh, "cell_quality"):  # pyvista >= 0.45
        q_mesh = mesh.cell_quality(quality_measure=measurement, null_value=np.nan)
        return np.asarray(q_mesh.cell_data[measurement])

    q_mesh = mesh.compute_cell_quality(quality_measure=measurement, null_value=np.nan)
    return np.asarray(q_mesh.cell_data["CellQuality"])


def _normal_extent(mesh, cell_ids, origin, normal):
    """
    Lowest and highest projection of each cell's points on a direction.

    For cell i: min/max over its points P of (P - origin[i]) . normal[i].
    """

    connectivity = np.asarray(mesh.cell_connectivity)
    offsets = _cell_offsets(mesh)

    start = offsets[cell_ids]
    size = offsets[cell_ids + 1] - start

    # Pad shorter cells by repeating their last point
    k = np.arange(size.max())
    index = start[:, None] + np.minimum(k[None, :], size[:, None] - 1)

    points = np.asarray(mesh.points)[connectivity[index]]
    projection = np.einsum("ijk,ik->ij", points - origin[:, None, :], normal)

    return projection.min(axis=1), projection.max(axis=1)


class LoadSimulation:
    """Representa uma simulação OpenFOAM e fornece acesso aos dados."""

    def __init__(self, sim_path: str, time_step: float | None = None):

        if not sim_path:
            raise ValueError("sim_path não pode estar vazio")

        self.sim_path = sim_path


        self._foam_file = os.path.join(sim_path, "caso.foam")
        if not os.path.exists(self._foam_file):
            raise FileNotFoundError(f"{self._foam_file} não encontrado")


        self.case = pv.OpenFOAMReader(self._foam_file)

        self.available_times = list(self.case.time_values)
        if not self.available_times:
            raise ValueError("Nenhum time step encontrado")


        if time_step is None:
            self.time_step = self.available_times[-1]
        else:
            self._validate_time(time_step)
            self.time_step = time_step


        self._load_time(self.time_step)



    def _validate_time(self, time):
        if not np.isclose(self.available_times, time).any():
            raise ValueError(
                f"Time step inválido: {time}\n"
                f"Disponíveis: {self.available_times}"
            )

    def _load_time(self, time):
        """Carrega dados de um determinado tempo."""
        self.case.set_active_time_value(time)
        self.mesh = self.case.read()
        self.internal_mesh = self._get_internal_mesh()
        self.boundaries = self._get_boundaries()
        self.time_step = time


    def _get_internal_mesh(self):
        try:
            return self.mesh["internalMesh"]
        except KeyError:
            return None

    def _get_boundaries(self):
        """
        Patch name -> pv.PolyData.

        The OpenFOAM reader nests every patch inside a single "boundary"
        block; it is flattened here so each patch is its own entry.
        """
        boundaries = {}

        for name in self.mesh.keys():

            if name == "internalMesh":
                continue

            block = self.mesh[name]

            if isinstance(block, pv.MultiBlock):
                for patch in block.keys():
                    if block[patch] is not None:
                        boundaries[patch] = block[patch]

            elif block is not None:
                boundaries[name] = block

        return boundaries



    def __repr__(self):
        return (
            f"Simulation(path='{self.sim_path}', "
            f"time_step={self.time_step}, "
            f"n_boundaries={len(self.boundaries)})"
        )
class MeshVerification:
    """Fornece utilitários para visualização e análise de qualidade de malha."""

    def __init__(self, sim: LoadSimulation):
        self.sim = sim
        self.internal_mesh = sim.internal_mesh
        self.boundaries = sim.boundaries

        if self.internal_mesh is None:
            raise ValueError("A simulação não possui 'internalMesh'")

        # Computed once, on first use
        self._oriented = None
        self._centers = None
        self._growth = None

    # =========================
    # 🔹 UTILITÁRIO INTERNO
    # =========================
    def _get_slice_params(self, mesh, plane, value):
        """(normal, origin, plane) of a slice; value=None = domain centre."""

        plane = str(plane).strip().lower()

        if plane not in _VIEWS:
            raise ValueError("Plano deve ser 'xy', 'xz' ou 'yz'")

        axis = _NORMAL_AXIS[plane]
        low, high = mesh.bounds[2 * axis], mesh.bounds[2 * axis + 1]

        if value is None:
            value = (low + high) / 2

        elif not low <= value <= high:
            raise ValueError(
                f"value={value} is outside the domain: "
                f"{'xyz'[axis]} goes from {low:g} to {high:g}"
            )

        normal = [0, 0, 0]
        normal[axis] = 1

        origin = list(mesh.center)
        origin[axis] = value

        return tuple(normal), tuple(origin), plane

    def _oriented_mesh(self):
        """
        The mesh with every cell the right way round (computed once).

        OpenFOAM's reader hands the prism-layer cells (wedges) to VTK with
        their points in reverse order, so VTK sees them inside out: negative
        volumes and negative Jacobians for every prism. This copy reorders
        such cells so volumes and quality measures come out right. The
        loaded mesh itself is not changed.
        """

        if self._oriented is None:

            mesh = self.internal_mesh

            volume = mesh.compute_cell_sizes(
                length=False, area=False, volume=True
            ).cell_data["Volume"]

            inverted = np.asarray(volume) < 0

            if not inverted.any():
                self._oriented = mesh

            else:
                fixed = mesh.copy(deep=True)

                # A view on the VTK connectivity array: writes go straight in
                connectivity = fixed.cell_connectivity
                offsets = _cell_offsets(fixed)
                types = np.asarray(fixed.celltypes)

                for cell_type, order in _REORIENT.items():

                    ids = np.flatnonzero(inverted & (types == cell_type))

                    if ids.size:
                        index = offsets[ids, None] + np.arange(len(order))
                        connectivity[index] = connectivity[index][:, order]

                fixed.GetCells().Modified()
                fixed.Modified()

                self._oriented = fixed

        return self._oriented

    def _cell_centers(self):

        if self._centers is None:
            self._centers = np.asarray(self.internal_mesh.cell_centers().points)

        return self._centers

    def _cell_type_names(self):

        types = np.asarray(self.internal_mesh.celltypes)
        names = np.empty(types.size, dtype=object)

        for cell_type in np.unique(types):
            names[types == cell_type] = pv.CellType(int(cell_type)).name

        return names

    # =========================
    # 🔹 VISUALIZAÇÃO
    # =========================
    def plot_mesh(self, plane="xy", value=None):
        mesh = self.internal_mesh

        normal, origin, camera = self._get_slice_params(mesh, plane, value)
        sliced = mesh.slice(normal=normal, origin=origin)

        print("Células no slice:", sliced.n_cells)

        p = pv.Plotter(window_size=[1200, 900])
        p.set_background("white")

        p.add_mesh(
            sliced,
            style="surface",
            color="lightblue",
            show_edges=True,
            edge_color="black",
            line_width=0.5
        )

        _set_camera(p, camera)
        p.show()

    def save_plot_mesh(self, filename="mesh.png", out_dir="", plane="xy", value=None):
        if not filename.endswith(".png"):
            filename += ".png"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        mesh = self.internal_mesh
        normal, origin, camera = self._get_slice_params(mesh, plane, value)

        sliced = mesh.slice(normal=normal, origin=origin)

        p = pv.Plotter(off_screen=True, window_size=_WINDOW_SIZE)
        p.set_background("white")

        p.add_mesh(
            sliced,
            style="surface",
            color="lightblue",
            show_edges=True,
            edge_color="black",
            line_width=1,
        )

        _set_camera(p, camera)
        p.screenshot(filepath)
        p.close()

        print(f"Imagem salva em: {filepath}")

        return filepath

    # =========================
    # 🔹 QUALIDADE
    # =========================
    def _compute_quality(self, measurement):
        """Values of one quality measure for every cell, and its column name."""

        measurement = measurement.lower()
        self.measurement = measurement

        mesh = self._oriented_mesh()

        if measurement == "volume":
            sizes = mesh.compute_cell_sizes(length=False, area=False, volume=True)
            values = np.abs(np.asarray(sizes.cell_data["Volume"]))
        else:
            values = _cell_quality(mesh, measurement)

        return values, measurement

    def quality_df(self, measurement):
        """
        Retorna um DataFrame contendo os valores da métrica de qualidade.

        Parameters
        ----------
        measurement : str
            Métrica de qualidade: "volume" or any pyvista cell-quality
            measure ("scaled_jacobian", "aspect_ratio", "condition", ...).

        Returns
        -------
        pandas.DataFrame
            cell_id | <measurement> | x | y | z | cell_type
            x, y, z are cell centres. Cells whose type the measure does not
            cover (e.g. aspect_ratio on prism cells) get NaN.
        """
        values, column = self._compute_quality(measurement)
        centers = self._cell_centers()

        return pd.DataFrame({
            "cell_id": np.arange(self.internal_mesh.n_cells),
            column: values,
            "x": centers[:, 0],
            "y": centers[:, 1],
            "z": centers[:, 2],
            "cell_type": self._cell_type_names(),
        })

    def quality_df_to_csv(self,df, filename="quality_df.csv", out_dir=""):
        if not filename.endswith(".csv"):
            filename += ".csv"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        df.to_csv(filepath, index=False)

        print(f"O arquivo foi salvo em: {filepath}")

        return filepath

    def quality_plot(
        self,
        measurement,
        filename="quality.png",
        plane="xy",
        out_dir=".",
        value=None,
        clim=None
    ):
        """
        PNG of a slice coloured by a quality measure.

        Cells the measure does not apply to are grey. "volume" uses a
        logarithmic colour scale (cell sizes span several orders of
        magnitude).
        """

        if not filename.endswith(".png"):
            filename += ".png"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        values, column = self._compute_quality(measurement)

        # Shallow copy: the new array does not end up in the shared mesh
        mesh_q = self._oriented_mesh().copy(deep=False)
        mesh_q.cell_data[column] = values

        normal, origin, camera = self._get_slice_params(
            mesh_q,
            plane,
            value
        )

        slice_mesh = mesh_q.slice(
            normal=normal,
            origin=origin
        )

        p = pv.Plotter(off_screen=True, window_size=_WINDOW_SIZE)
        p.set_background("white")

        p.add_mesh(
            slice_mesh,
            scalars=column,
            preference="cell",
            cmap="jet",
            clim=clim,
            log_scale=(column == "volume"),
            nan_color="lightgray",
            show_edges=False,
            scalar_bar_args=_scalar_bar_args(*_value_range(values, clim))
        )

        _set_camera(p, camera)

        p.screenshot(filepath)
        p.close()

        print(f"Imagem salva em: {filepath}")

        del mesh_q

        return filepath

    # =========================
    # 🔹 GROWTH RATE
    # =========================
    def _face_patches(self, face_centers):
        """Name of the patch each boundary face belongs to."""

        names, centers = [], []

        for name, patch in self.boundaries.items():

            if patch is None or patch.n_cells == 0:
                continue

            centers.append(np.asarray(patch.cell_centers().points))
            names.append(np.full(patch.n_cells, name, dtype=object))

        if not centers:
            return np.full(len(face_centers), "", dtype=object)

        _, nearest = cKDTree(np.vstack(centers)).query(face_centers)

        return np.concatenate(names)[nearest]

    def _compute_growth_rate(self):
        """
        Near-wall growth ratio of every boundary face (computed once).

        For each face on the boundary of the fluid (walls, people, tables,
        diffusers, inlets, outlets):
            first_cell_height   extent of the cell on the face, measured
                                along the face normal (first-layer height)
            second_cell_height  extent, along the same normal, of the next
                                cell away from the boundary
            growth_rate         second_cell_height / first_cell_height
        Inside prism layers this is the layer growth ratio of the mesh
        preset (1.30 for "quick").

        Returns (surface, DataFrame): the boundary faces as pv.PolyData and
        one DataFrame row per face, in the same order.
        """

        if self._growth is not None:
            return self._growth

        mesh = self._oriented_mesh()

        try:
            surface = mesh.extract_surface(
                pass_pointid=False, pass_cellid=True, algorithm="dataset_surface"
            )
        except TypeError:  # pyvista without the `algorithm` keyword
            surface = mesh.extract_surface(pass_pointid=False, pass_cellid=True)

        # Cell each boundary face belongs to
        owner = np.asarray(surface.cell_data["vtkOriginalCellIds"]).astype(np.int64)

        face_centers = np.asarray(surface.cell_centers().points)

        normals = np.array(
            surface.compute_normals(
                cell_normals=True,
                point_normals=False,
                split_vertices=False,
                consistent_normals=False,
                auto_orient_normals=False,
            ).cell_data["Normals"],
            dtype=float,
        )

        # Point every normal into the fluid (towards its cell)
        centers = self._cell_centers()
        inward = np.einsum("ij,ij->i", centers[owner] - face_centers, normals)
        normals[inward < 0] *= -1

        low1, high1 = _normal_extent(mesh, owner, face_centers, normals)
        first = high1 - low1

        # A quarter of a cell past the first cell lies inside the second one
        probes = face_centers + normals * (high1 + 0.25 * first)[:, None]
        second_id = np.asarray(mesh.find_containing_cell(probes), dtype=np.int64).ravel()

        found = (second_id >= 0) & (second_id != owner) & (first > 0)

        second = np.full(len(owner), np.nan)

        if found.any():
            low2, high2 = _normal_extent(
                mesh, second_id[found], face_centers[found], normals[found]
            )
            second[found] = high2 - low2

        growth = second / np.where(first > 0, first, np.nan)

        df = pd.DataFrame({
            "cell_id": owner,
            "patch": self._face_patches(face_centers),
            "growth_rate": growth,
            "first_cell_height": first,
            "second_cell_height": second,
            "x": face_centers[:, 0],
            "y": face_centers[:, 1],
            "z": face_centers[:, 2],
        })

        self._growth = (surface, df)

        return self._growth

    def growth_rate_df(self):
        """
        One row per boundary face:
            cell_id | patch | growth_rate | first_cell_height |
            second_cell_height | x | y | z
        cell_id is the wall cell, x, y, z the centre of the face, heights in
        metres. growth_rate is NaN where no second cell was found.
        """
        _, df = self._compute_growth_rate()
        return df.copy()

    def growth_rate_df_to_csv(self, filename="growth_rate.csv", out_dir=""):
        if not filename.endswith(".csv"):
            filename += ".csv"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        df = self.growth_rate_df()
        df.to_csv(filepath, index=False)

        print(f"O arquivo foi salvo em: {filepath}")

        return filepath

    def plot_growth_rate(
        self,
        filename="growth_rate.png",
        plane="xy",
        out_dir=".",
        value=None,
        clim=None
    ):
        """
        Gera uma imagem do Growth Rate da malha.

        The boundary surfaces (walls, people, tables, diffusers...) are
        coloured by the growth ratio of their near-wall cells, in a cutaway
        view: everything between the cutting plane and the camera is
        removed, so the inside of the room is visible.

        Parameters
        ----------
        filename : str, optional
            Nome do arquivo de saída.
        plane : {"xy", "xz", "yz"}, optional
            Plano de corte (also sets the viewing direction).
        out_dir : str, optional
            Diretório onde a imagem será salva.
        value : float, optional
            Coordenada do plano de corte. Caso None, utiliza o plano central.
        clim : (float, float), optional
            Colour range. None = centred on the median growth ratio (the
            typical layer value sits mid-scale) and wide enough to reach the
            1st and 99th percentiles.
        """

        if not filename.endswith(".png"):
            filename += ".png"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        surface, df = self._compute_growth_rate()

        surface = surface.copy(deep=False)
        surface.cell_data["growth_rate"] = df["growth_rate"].to_numpy()

        # Define plano de corte
        normal, origin, camera = self._get_slice_params(
            self.internal_mesh,
            plane,
            value
        )

        # Keep the side of the plane away from the camera
        position, _ = _VIEWS[camera]
        cut = surface.clip(normal=position, origin=origin, invert=True)

        if clim is None:
            finite = df["growth_rate"].to_numpy()
            finite = finite[np.isfinite(finite)]

            if finite.size:
                center = np.median(finite)
                spread = np.abs(np.percentile(finite, [1, 99]) - center).max()
                spread = max(spread, 0.05)
                clim = (center - spread, center + spread)

        # Configuração do plot
        p = pv.Plotter(off_screen=True, window_size=_WINDOW_SIZE)
        p.set_background("white")

        p.add_mesh(
            cut,
            scalars="growth_rate",
            preference="cell",
            cmap="jet",
            clim=clim,
            nan_color="lightgray",
            ambient=0.3,
            scalar_bar_args=_scalar_bar_args(*_value_range(df["growth_rate"], clim))
        )

        _set_camera(p, camera)

        p.screenshot(filepath)
        p.close()

        print(f"Imagem salva em: {filepath}")

        return filepath
