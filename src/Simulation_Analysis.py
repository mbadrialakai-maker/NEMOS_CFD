import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv
import re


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


def _check_plane(plane):

    plane = str(plane).strip().lower()

    if plane not in _VIEWS:
        raise ValueError("Plano deve ser 'xy', 'xz' ou 'yz'")

    return plane


def _plane_position(mesh, plane, value):
    """Position of the plane along its normal axis (None = domain centre)."""

    axis = _NORMAL_AXIS[plane]
    low, high = mesh.bounds[2 * axis], mesh.bounds[2 * axis + 1]

    if value is None:
        return (low + high) / 2

    if not low <= value <= high:
        raise ValueError(
            f"value={value} is outside the domain: "
            f"{'xyz'[axis]} goes from {low:g} to {high:g}"
        )

    return float(value)


def _plane_tag(plane, value):
    """('xz', 1.1) -> 'xz_y1.100'. Keeps slices of one plane apart in file names."""

    return f"{plane}_{'xyz'[_NORMAL_AXIS[plane]]}{value:.3f}"


def _set_camera(plotter, plane):

    position, view_up = _VIEWS[plane]
    plotter.view_vector(position, viewup=view_up)


def _scalar_bar_args(low=None, high=None):
    """
    Colour-bar settings. The labels get enough significant digits to stay
    distinct over the plotted range (low, high): 4 for |U| from 0 to 2 m/s,
    8 for p_rgh between 101323.7 and 101326.7 Pa.
    """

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


def _to_scalar(field, data):
    """
    One value per point/cell for any field, as (name, values).

    Vectors become their magnitude ("<field>_mag"), symmetric tensors
    sqrt(xx + yy + zz) ("<field>_rms"), TPrime2Mean its square root ("T_rms")
    and any other multi-component array its first component ("<field>_0").
    """

    data = np.asarray(data)

    if data.ndim == 1:

        if field == "TPrime2Mean":
            return "T_rms", np.sqrt(np.maximum(data, 0))

        return field, data

    ncomp = data.shape[1]

    if ncomp == 3:
        return f"{field}_mag", np.linalg.norm(data, axis=1)

    if ncomp == 6:
        return f"{field}_rms", np.sqrt(
            np.maximum(data[:, 0] + data[:, 3] + data[:, 5], 0)
        )

    return f"{field}_0", data[:, 0]


class LoadSimulation:
    """
    Representa uma simulação OpenFOAM.
    """

    def __init__(self, sim_path, time_step=None):

        if not sim_path:
            raise ValueError("sim_path não pode estar vazio")

        self.sim_path = sim_path

        base = os.path.join(sim_path, "caso.foam")

        if not os.path.exists(base):
            raise FileNotFoundError(f"{base} não encontrado")

        self.case = pv.OpenFOAMReader(base)

        self.available_times = list(self.case.time_values)

        if not self.available_times:
            raise ValueError("Nenhum timestep encontrado")

        # time_step=None -> last written time
        if time_step is None:
            time_step = self.available_times[-1]

        self.set_time(time_step)

    # =====================================================
    # TIME
    # =====================================================

    def _match_time(self, time):
        """The written time step equal to `time` (within rounding)."""

        times = np.asarray(self.available_times, dtype=float)
        match = np.isclose(times, float(time))

        if not match.any():
            raise ValueError(
                f"Time step inválido: {time}. "
                f"Disponíveis: {self.available_times}"
            )

        return self.available_times[int(np.argmax(match))]

    def set_time(self, time):
        """Load another written time step (one of `available_times`)."""

        time = self._match_time(time)

        self.case.set_active_time_value(time)

        self.time_step = time

        self.mesh = self.case.read()

        self.internal_mesh = self._get_internal_mesh()

        self.boundaries = self._get_boundaries()

    # =====================================================
    # MESH
    # =====================================================

    def _get_internal_mesh(self):

        try:
            return self.mesh["internalMesh"]

        except KeyError:
            return None

    def _get_boundaries(self):
        """
        Patch name -> pv.PolyData.

        The OpenFOAM reader nests every patch inside a single "boundary"
        block; it is flattened here so each patch (wall, outlet, Person_1,
        ...) is its own entry.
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

    def _list_boundaries(self):

        return list(self.boundaries.keys())

    # =====================================================
    # REPRESENTAÇÃO
    # =====================================================

    def __repr__(self):

        return (
            f"Simulation("
            f"path='{self.sim_path}', "
            f"time_step={self.time_step}, "
            f"n_boundaries={len(self.boundaries)}"
            f")"
        )

    # =====================================================
    # PROBES
    # =====================================================

    def _read_field_probe(
        self,
        probe_path,
        field,
        time=None,
        return_type="numpy"
    ):



        if os.path.isabs(probe_path):
            base_path = probe_path
        else:
            base_path = os.path.join(
                self.sim_path,
                "postProcessing",
                probe_path
            )

        if not os.path.exists(base_path):
            raise FileNotFoundError(base_path)

        contents = os.listdir(base_path)

        # -------------------------------------------------
        # Caso exista diretamente o arquivo
        # -------------------------------------------------

        if field in contents:

            file_list = [
                os.path.join(base_path, field)
            ]

        else:

            time_dirs = []

            for item in contents:
                try:
                    float(item)
                    time_dirs.append(item)
                except ValueError:
                    pass

            time_dirs = sorted(
                time_dirs,
                key=float
            )

            if len(time_dirs) == 0:
                raise ValueError(
                    "Nenhum diretório de tempo encontrado."
                )

            if time is not None:

                # Compare as numbers: time=100.0 must find the folder "100"
                time_dirs = [
                    t for t in time_dirs
                    if np.isclose(float(t), float(time))
                ][:1]

                if not time_dirs:
                    raise ValueError(
                        f"Time {time} não encontrado."
                    )

            file_list = [
                os.path.join(base_path, t, field)
                for t in time_dirs
            ]

        # -------------------------------------------------
        # Leitura
        # -------------------------------------------------

        times = []
        values = []

        labels = []
        labels_read = False

        for file_path in file_list:

            if not os.path.exists(file_path):
                continue

            with open(file_path, "r") as f:

                for line in f:

                    line = line.strip()

                    if not line:
                        continue

                    # -----------------------------------------
                    # Cabeçalho dos probes
                    # -----------------------------------------

                    if line.startswith("# Probe"):

                        if not labels_read:

                            m = re.search(
                                r"# Probe\s+(\d+)\s+\(([^)]+)\)",
                                line
                            )

                            if m:

                                probe = int(m.group(1))
                                coord = m.group(2)

                                while len(labels) <= probe:
                                    labels.append(None)

                                labels[probe] = (
                                    f"Probe {probe} ({coord})"
                                )

                        continue

                    if line.startswith("#"):

                        labels_read = True
                        continue

                    # -----------------------------------------
                    # Dados
                    # -----------------------------------------

                    line = (
                        line.replace("(", "")
                            .replace(")", "")
                    )

                    data = line.split()

                    times.append(float(data[0]))

                    values.append(
                        [float(v) for v in data[1:]]
                    )

            labels_read = True

        if not times:
            raise ValueError(
                f"Nenhum dado de '{field}' encontrado em {base_path}"
            )

        times = np.asarray(times)
        values = np.asarray(values)

        # Ordena por tempo
        idx = np.argsort(times)

        times = times[idx]
        values = values[idx]

        # Remove tempos repetidos
        times, unique = np.unique(
            times,
            return_index=True
        )

        values = values[unique]

        if values.shape[1] == 1:
            values = values[:, 0]

        if return_type == "dataframe":

            if values.ndim == 1:

                df = pd.DataFrame({
                    "Time": times,
                    field: values
                })

            else:

                cols = [
                    f"{field}_{i}"
                    for i in range(values.shape[1])
                ]

                df = pd.DataFrame(
                    values,
                    columns=cols
                )

                df.insert(0, "Time", times)

            return df, labels

        return times, values, labels


# =========================================================
# ANÁLISE
# =========================================================

class SimulationAnalysis:

    def __init__(self, sim):

        if sim is None:
            raise ValueError("sim não pode ser vazio")

        self.sim = sim

    @property
    def internal_mesh(self):
        """The mesh at the simulation's current time (follows sim.set_time)."""

        return self.sim.internal_mesh

    def probe_to_excel(
        self,
        probe_path,
        field,
        output_excel=None,
        time=None
    ):
        """
        Lê um arquivo de probe do OpenFOAM e exporta para Excel.

        Parameters
        ----------
        probe_path : str
            Caminho da pasta do probe.
        field : str
            Nome do arquivo (T, U, p, etc.).
        output_excel : str, optional
            Caminho do arquivo .xlsx.
            Se None, utiliza "<field>.xlsx".
        time : float, optional
            Time step desejado. Se None, lê todos.

        Returns
        -------
        pandas.DataFrame
        """

        # reutiliza o leitor de LoadSimulation
        df, _ = self.sim._read_field_probe(
            probe_path,
            field,
            time=time,
            return_type="dataframe"
        )

        # Nome padrão
        if output_excel is None:
            output_excel = f"{field}.xlsx"

        # Garante que a pasta exista
        out_dir = os.path.dirname(output_excel)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

        # Exporta
        df.to_excel(output_excel, index=False)

        print(f"Arquivo salvo em: {output_excel}")

        return df


    def plot(
        self,
        parameter,
        out_dir,
        plane="xy",
        value=None,
        clim=None
    ):
        """
        Slice the domain with a plane and save a PNG of one field.

        Parameters
        ----------
        parameter : str
            Field name, one of sim.internal_mesh.array_names ("T", "U",
            "p_rgh", "k", ...). Vectors are drawn as their magnitude
            (U -> U_mag), symmetric tensors as sqrt(xx+yy+zz) (R -> R_rms)
            and TPrime2Mean as T_rms.
        out_dir : str
            Folder for the PNG (created if missing).
        plane : {"xy", "xz", "yz"}
            NEMOS rooms are y-up: "xy" and "yz" are vertical planes, "xz" is
            horizontal.
        value : float, optional
            Plane position along its normal axis (z for "xy", y for "xz",
            x for "yz"). None = centre of the domain.
        clim : (float, float), optional
            Fixed colour range. Use the same one to compare images.

        Returns
        -------
        str
            Path of the PNG, <parameter>_<plane>_<axis><value>_t<time>.png
            (e.g. T_xz_y1.100_t300.png).
        """

        mesh = self.internal_mesh

        if mesh is None:
            raise ValueError("Mesh vazio")

        plane = _check_plane(plane)
        value = _plane_position(mesh, plane, value)

        axis = _NORMAL_AXIS[plane]
        normal = [0, 0, 0]
        normal[axis] = 1
        origin = list(mesh.center)
        origin[axis] = value

        sliced = mesh.slice(
            normal=normal,
            origin=origin
        )

        if sliced.n_points == 0:
            raise ValueError(
                f"The {plane} plane at {'xyz'[axis]} = {value:g} "
                "does not cut the fluid"
            )

        # Point data (interpolated) gives smooth images for every field;
        # cell data only if the field has no point values.
        if parameter in sliced.point_data:
            preference = "point"
            arrays = sliced.point_data

        elif parameter in sliced.cell_data:
            preference = "cell"
            arrays = sliced.cell_data

        else:
            raise KeyError(
                f"Field '{parameter}' not found. "
                f"Available: {sorted(set(mesh.array_names))}"
            )

        name, processed = _to_scalar(parameter, arrays[parameter])

        if name != parameter:
            arrays[name] = processed

        # -------------------------------------------------
        # plot
        # -------------------------------------------------

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

        filename = (
            f"{parameter}_{_plane_tag(plane, value)}"
            f"_t{self.sim.time_step:g}.png"
        )

        filepath = os.path.join(out_dir, filename)

        p = pv.Plotter(
            off_screen=True,
            window_size=_WINDOW_SIZE
        )

        p.set_background("white")

        p.add_mesh(
            sliced,
            scalars=name,
            preference=preference,
            cmap="jet",
            clim=clim,
            scalar_bar_args=_scalar_bar_args(*_value_range(processed, clim))
        )

        _set_camera(p, plane)

        p.screenshot(filepath)

        p.close()

        return filepath

    # =====================================================
    # PROBES
    # =====================================================

    def get_probe_data(
        self,
        probe_path,
        field,
        magnitude=False,
        rms=False,
        return_dataframe=False
    ):
        """
        Time history of a `probes` function object, organised per probe.

        `rms` is kept for compatibility and has no effect: tensor fields
        (R, ReStress, UPrime2Mean) are always reduced to sqrt(xx+yy+zz).
        """

        times, values, labels = self.sim._read_field_probe(
            probe_path,
            field
        )

        values = np.asarray(values)

        # Número de componentes por probe
        if field == "U":
            ncomp = 3

        elif field in ["R", "ReStress", "UPrime2Mean"]:
            ncomp = 6

        else:
            ncomp = 1

        # ---------------------------------------------------------
        # Escalar
        # ---------------------------------------------------------

        if ncomp == 1:

            processed = values

        # ---------------------------------------------------------
        # Vetor ou tensor
        # ---------------------------------------------------------

        else:

            if values.ndim == 1:

                raise ValueError(
                    "Arquivo incompatível com o campo."
                )

            if values.shape[1] % ncomp != 0:

                raise ValueError(
                    f"Número de colunas incompatível para '{field}'."
                )

            n_probes = values.shape[1] // ncomp

            processed = values.reshape(
                len(times),
                n_probes,
                ncomp
            )

            # Magnitude da velocidade
            if field == "U" and magnitude:

                processed = np.linalg.norm(
                    processed,
                    axis=2
                )

            # RMS do tensor
            elif field in ["R", "ReStress", "UPrime2Mean"]:

                xx = processed[:, :, 0]
                yy = processed[:, :, 3]
                zz = processed[:, :, 5]

                processed = np.sqrt(
                    np.maximum(xx + yy + zz, 0)
                )

        # ---------------------------------------------------------
        # DataFrame
        # ---------------------------------------------------------

        if return_dataframe:

            if processed.ndim == 1:

                return pd.DataFrame({
                    "Time": times,
                    field: processed
                })

            elif processed.ndim == 2:

                cols = [
                    f"Probe_{i}"
                    for i in range(processed.shape[1])
                ]

                df = pd.DataFrame(
                    processed,
                    columns=cols
                )

                df.insert(0, "Time", times)

                return df

            else:

                data = {"Time": times}

                for p in range(processed.shape[1]):

                    for c in range(processed.shape[2]):

                        data[f"P{p}_{c}"] = processed[:, p, c]

                return pd.DataFrame(data)

        return times, processed, labels

    # =====================================================
    # PLOT PROBE
    # =====================================================

    def plot_probe(
            self,
            probe_path,
            field,
            magnitude=False,
            figsize=(10, 5)
        ):

        times, values, labels = self.get_probe_data(
            probe_path,
            field,
            magnitude=magnitude
        )

        def label(p):
            # Name of probe p, also when the file header lacked it
            if p < len(labels) and labels[p]:
                return labels[p]
            return f"Probe {p}"

        # -----------------------------------------------------
        # Campo escalar com um único probe
        # -----------------------------------------------------
        if values.ndim == 1:

            plt.figure(figsize=figsize)
            plt.plot(times, values, label=label(0))

            plt.title(f"Plot Probe - {field}")
            plt.xlabel("Time")
            plt.ylabel(field)
            plt.grid(True)
            plt.legend()
            plt.tight_layout()
            plt.show()

        # -----------------------------------------------------
        # Campo escalar com vários probes (ou |U|)
        # -----------------------------------------------------
        elif values.ndim == 2:

            plt.figure(figsize=figsize)

            for p in range(values.shape[1]):
                plt.plot(
                    times,
                    values[:, p],
                    label=label(p)
                )

            plt.title(f"Plot Probe - {field}")
            plt.xlabel("Time")
            plt.ylabel(f"|{field}|" if magnitude else field)
            plt.grid(True)
            plt.legend()
            plt.tight_layout()
            plt.show()

        # -----------------------------------------------------
        # Campo vetorial: componentes de cada probe
        # -----------------------------------------------------
        elif values.ndim == 3:

            componentes = ["x", "y", "z"]

            for p in range(values.shape[1]):

                plt.figure(figsize=figsize)

                for c in range(values.shape[2]):
                    plt.plot(
                        times,
                        values[:, p, c],
                        label=f"{field}{componentes[c]}"
                    )

                plt.title(f"{field} - {label(p)}")
                plt.xlabel("Time")
                plt.ylabel(field)
                plt.grid(True)
                plt.legend()
                plt.tight_layout()
                plt.show()

    # =====================================================
    # POINT / REGION VALUES
    # =====================================================

    def get_point_value(self, point_location, geometric_type=None,
                        interpolation_radius=0.1, field='T'):
        """
        Statistics of a field at a point or over a small region around it.

        Parameters
        ----------
        point_location : [x, y, z]
            Point (or centre of the region).
        geometric_type : {None, "sphere", "box", "plane"}
            None      the point itself
            "sphere"  the volume of a sphere of radius r
            "box"     the volume of a cube of half-side r (side 2r)
            "plane"   a square of half-side r in the xy plane (normal z)
            Regions are sampled on a regular grid of 11 points per axis.
        interpolation_radius : float
            r above (> 0). Ignored for a single point.
        field : str
            Field name. Vectors (U) are reduced to their magnitude.

        Returns
        -------
        dict
            {mean, min, max, std, n_points, n_invalid, field}, also printed.
            n_invalid counts sample points outside the fluid (inside a
            person, a table, outside the room); they are left out.
        """

        # Valida mesh
        if self.internal_mesh is None:
            raise ValueError("internal_mesh is not loaded")
        mesh = self.internal_mesh

        # Valida point_location
        try:
            point_location = np.array(point_location, dtype=float)
            if point_location.shape != (3,):
                raise ValueError
        except (ValueError, TypeError):
            raise ValueError("point_location must be a list or array with exactly 3 values [x, y, z]")

        # Valida raio
        if not isinstance(interpolation_radius, (int, float)) or interpolation_radius <= 0:
            raise ValueError("interpolation_radius must be a number greater than 0")

        # Valida campo
        if field not in mesh.array_names:
            raise KeyError(f"Field '{field}' not found in mesh. Available fields: {sorted(set(mesh.array_names))}")

        # Pontos de amostragem: o ponto, ou uma grade regular que preenche a região
        r = float(interpolation_radius)
        steps = np.linspace(-r, r, 11)

        if geometric_type is None:
            offsets = np.zeros((1, 3))

        elif geometric_type in ('sphere', 'box'):
            gx, gy, gz = np.meshgrid(steps, steps, steps, indexing="ij")
            offsets = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])

            if geometric_type == 'sphere':
                offsets = offsets[np.linalg.norm(offsets, axis=1) <= r * (1 + 1e-9)]

        elif geometric_type == 'plane':
            gx, gy = np.meshgrid(steps, steps, indexing="ij")
            offsets = np.column_stack([gx.ravel(), gy.ravel(), np.zeros(gx.size)])

        else:
            raise ValueError(f"geometric_type '{geometric_type}' not supported. "
                             f"Use: None, 'sphere', 'plane', 'box'")

        point_mesh = pv.PolyData(point_location + offsets)

        # Interpolação
        result = point_mesh.sample(mesh)
        values = np.asarray(result.point_data[field])

        # Detecta pontos fora da malha via máscara oficial do VTK
        valid_mask = np.asarray(result.point_data['vtkValidPointMask']).astype(bool)
        if not np.any(valid_mask):
            raise ValueError(f"Point {point_location.tolist()} is outside the mesh domain "
                             f"or returned no valid values")

        # Vetores -> magnitude (U -> U_mag)
        name, valid_values = _to_scalar(field, values[valid_mask])

        stats = {
            'mean':      float(np.mean(valid_values)),
            'min':       float(np.min(valid_values)),
            'max':       float(np.max(valid_values)),
            'std':       float(np.std(valid_values)),
            'n_points':  int(np.sum(valid_mask)),
            'n_invalid': int(np.sum(~valid_mask)),
            'field':     name
        }

        print(stats)

        return stats


class Regularization:

    def __init__(self, sim):
        if sim is None:
            raise ValueError("sim não pode ser vazio.")
        self.sim = sim


    def _internal_mesh(self):
        return self.sim.internal_mesh


    @staticmethod
    def _mask_outside(sampled):
        """
        NaN on every field at the points that fell outside the fluid (inside
        a person, a table...), where the sampling filter writes 0. Returns
        the mask of valid points.
        """

        valid_mask = np.asarray(sampled.point_data["vtkValidPointMask"]).astype(bool)

        for name in list(sampled.point_data.keys()):

            if name in ("vtkValidPointMask", "vtkGhostType"):
                continue

            data = np.asarray(sampled.point_data[name])

            if np.issubdtype(data.dtype, np.floating):
                data = data.copy()
                data[~valid_mask] = np.nan
                sampled.point_data[name] = data

        return valid_mask


    @staticmethod
    def _points_dataframe(sampled, valid_mask):
        """X, Y, Z, T, Ux, Uy, Uz, U of the points inside the fluid."""

        points = np.asarray(sampled.points)[valid_mask]
        T = np.asarray(sampled.point_data["T"])[valid_mask]
        U = np.asarray(sampled.point_data["U"])[valid_mask]

        df = pd.DataFrame({
            "X": points[:, 0],
            "Y": points[:, 1],
            "Z": points[:, 2],
            "T": T,
            "Ux": U[:, 0],
            "Uy": U[:, 1],
            "Uz": U[:, 2],
        })

        df["U"] = np.linalg.norm(U, axis=1)

        return df


    def reg2D(self, out_dir, n1, n2, plane="xy", value=None):
        """
        Resample the solution onto a regular n1 x n2 grid on a plane.

        n1 and n2 follow the plane's letters ("xz": n1 along x, n2 along z).
        value is the plane position along its normal axis (None = centre).

        Returns (DataFrame, pv.StructuredGrid) and writes
        <out_dir>/Sim_points_2D_<plane>_<axis><value>_t<time>.xlsx
        """

        mesh = self._internal_mesh()
        if mesh is None:
            raise ValueError("Malha interna não disponível.")

        current_time = self.sim.time_step

        plane = _check_plane(plane)
        value = _plane_position(mesh, plane, value)

        x_min, x_max, y_min, y_max, z_min, z_max = mesh.bounds
        if plane == "xy":
            x = np.linspace(x_min, x_max, n1)
            y = np.linspace(y_min, y_max, n2)
            X, Y = np.meshgrid(x, y, indexing="ij")
            Z = np.full_like(X, value)

        elif plane == "xz":
            x = np.linspace(x_min, x_max, n1)
            z = np.linspace(z_min, z_max, n2)
            X, Z = np.meshgrid(x, z, indexing="ij")
            Y = np.full_like(X, value)

        else:  # "yz"
            y = np.linspace(y_min, y_max, n1)
            z = np.linspace(z_min, z_max, n2)
            Y, Z = np.meshgrid(y, z, indexing="ij")
            X = np.full_like(Y, value)

        plane_structured = pv.StructuredGrid(X, Y, Z)
        plane_sampled = plane_structured.sample(mesh)

        plane_sampled.field_data["plane"] = np.array([plane])
        plane_sampled.field_data["value"] = np.array([value])

        valid_mask = self._mask_outside(plane_sampled)

        df = self._points_dataframe(plane_sampled, valid_mask)

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(
            out_dir,
            f"Sim_points_2D_{_plane_tag(plane, value)}_t{current_time:g}.xlsx"
        )
        df.to_excel(filepath, index=False)

        return df, plane_sampled


    def _build_plot(self, plane_sampled, scalar="T", clim=None, plotter=None):

        if scalar not in plane_sampled.point_data:
            raise ValueError(f"Variável '{scalar}' não encontrada.")

        name, values = _to_scalar(scalar, plane_sampled.point_data[scalar])

        if name != scalar:
            plane_sampled.point_data[name] = values

        p = plotter if plotter else pv.Plotter()
        p.set_background("white")

        p.add_mesh(plane_sampled, scalars=name, cmap="jet", clim=clim,
                   nan_opacity=0,
                   scalar_bar_args=_scalar_bar_args(*_value_range(values, clim)))
        _set_camera(p, str(plane_sampled.field_data["plane"][0]))

        return p

    def plot_2D(self, plane_sampled, scalar="T", clim=None):
        p = self._build_plot(plane_sampled, scalar, clim)
        p.show()

    def save_plot_2D_reg(self, plane_sampled, scalar="T", filename="2D.png", out_dir="", clim=None):

        if not filename.endswith(".png"):
            filename += ".png"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        p = pv.Plotter(off_screen=True, window_size=_WINDOW_SIZE)
        self._build_plot(plane_sampled, scalar, clim, plotter=p)

        p.screenshot(filepath)
        p.close()

        print(f"Imagem salva em: {filepath}")

        return filepath


    def reg3D(self, nx, ny, nz, out_dir):
        """
        Resample the solution onto a regular nx x ny x nz grid over the
        whole domain.

        Returns (DataFrame, pv.StructuredGrid) and writes
        <out_dir>/Sim_points_3D_<nx>x<ny>x<nz>_t<time>.csv
        """

        mesh = self._internal_mesh()
        if mesh is None:
            raise ValueError("Malha interna não disponível")

        current_time = self.sim.time_step

        x_min, x_max, y_min, y_max, z_min, z_max = mesh.bounds

        x = np.linspace(x_min, x_max, nx)
        y = np.linspace(y_min, y_max, ny)
        z = np.linspace(z_min, z_max, nz)

        X, Y, Z = np.meshgrid(x, y, z, indexing="ij")

        grid = pv.StructuredGrid(X, Y, Z)
        grid_sampled = grid.sample(mesh)

        valid_mask = self._mask_outside(grid_sampled)

        df = self._points_dataframe(grid_sampled, valid_mask)

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(
            out_dir,
            f"Sim_points_3D_{nx}x{ny}x{nz}_t{current_time:g}.csv"
        )
        df.to_csv(filepath, index=False)

        grid_sampled.field_data["nx"] = np.array([nx])
        grid_sampled.field_data["ny"] = np.array([ny])
        grid_sampled.field_data["nz"] = np.array([nz])

        return df, grid_sampled


    def _build_plot_3D(self, grid_sampled, scalar="T", clim=None, plotter=None):

        if scalar not in grid_sampled.point_data:
            raise ValueError(f"Variável '{scalar}' não encontrada.")

        name, values = _to_scalar(scalar, grid_sampled.point_data[scalar])

        if name != scalar:
            grid_sampled.point_data[name] = values

        p = plotter if plotter else pv.Plotter()
        p.set_background("white")

        p.add_mesh(grid_sampled, scalars=name, cmap="jet", clim=clim,
                   nan_opacity=0, opacity=0.85,
                   scalar_bar_args=_scalar_bar_args(*_value_range(values, clim)))

        # Isometric view with the room upright (y up)
        p.view_vector((1, 1, 1), viewup=(0, 1, 0))

        return p

    def plot_reg_3D(self, grid_sampled, scalar="T", clim=None):
        p = self._build_plot_3D(grid_sampled, scalar, clim)
        p.show()

    def save_plot_3D_reg(self, grid_sampled, scalar="T", filename="3D.png", out_dir="", clim=None):

        if not filename.endswith(".png"):
            filename += ".png"

        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        filepath = os.path.join(out_dir, filename)

        p = pv.Plotter(off_screen=True, window_size=_WINDOW_SIZE)
        self._build_plot_3D(grid_sampled, scalar, clim, plotter=p)

        p.screenshot(filepath)
        p.close()

        print(f"Imagem salva em: {filepath}")

        return filepath
