#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# @Author: José Sánchez-Gallego (gallegoj@uw.edu)
# @Date: 2024-08-13
# @Filename: create_confSummaryS.py
# @License: BSD 3-clause (http://www.opensource.org/licenses/BSD-3-Clause)

from __future__ import annotations

import logging
import multiprocessing
import os
import pathlib
import re
import tempfile
from functools import partial

from typing import TYPE_CHECKING

import numpy
import polars
from astropy.table import Table
from rich.progress import track

from sdsstools._vendor.yanny import write_ndarray_to_yanny, yanny
from sdsstools.logger import get_logger
from target_selection.skies import is_valid_sky


if TYPE_CHECKING:
    pass


ROOT_DIR = pathlib.Path(__file__).parents[2]

# List of directories to skip. The path is relative to the root directory.
# Add paths here once all the files in that directory have been processed to
# speed up the process.
SKIP_DIRECTORIES: list[str] = [
    "apo/summary_files/000XXX",
    "apo/summary_files/001XXX",
    "apo/summary_files/002XXX",
    "apo/summary_files/003XXX",
    "apo/summary_files/004XXX",
    "apo/summary_files/005XXX",
    "apo/summary_files/006XXX",
    "apo/summary_files/007XXX",
    "apo/summary_files/008XXX",
    "apo/summary_files/009XXX",
    "apo/summary_files/010XXX",
    "apo/summary_files/011XXX",
    "apo/summary_files/012XXX",
    "apo/summary_files/013XXX",
    "apo/summary_files/014XXX",
    "apo/summary_files/015XXX",
    "apo/summary_files/016XXX",
    "apo/summary_files/017XXX",
    "apo/summary_files/018XXX",
    "apo/summary_files/019XXX",
    "apo/summary_files/020XXX",
    "lco/summary_files/10000XXX",
    "lco/summary_files/10001XXX",
    "lco/summary_files/10002XXX",
    "lco/summary_files/10003XXX",
    "lco/summary_files/10004XXX",
    "lco/summary_files/10005XXX",
    "lco/summary_files/10006XXX",
    "lco/summary_files/10007XXX",
    "lco/summary_files/10008XXX",
    "lco/summary_files/10009XXX",
    "lco/summary_files/10010XXX",
    "lco/summary_files/10011XXX",
    "lco/summary_files/10012XXX",
    "lco/summary_files/10013XXX",
    "lco/summary_files/10014XXX",
    "lco/summary_files/10015XXX",
    "lco/summary_files/10016XXX",
]

# List of catalogues against which to validate the sky coordinates.
CATALOGUES: list[str] = ["gaia_dr3_source", "twomass_psc", "tycho2", "twomass_xsc"]

# Name of the fake carton to assign to valid skies.
CARTON: str = "ops_sky_apogee_best_unassigned"

# Connection URI.
DATABASE_URI: str = "postgresql://sdss_user@operations.sdss.org/sdss5db"


log = get_logger("sdsscore.create_confsummarys", use_rich_handler=True)


def read_confSummary(path: str | pathlib.Path) -> tuple[dict, polars.DataFrame]:
    """Reads a configuration summary file and returns the header and data frame."""

    if not os.path.exists(str(path)):
        raise FileNotFoundError(f"{path} does not exist.")

    y = yanny(str(path))
    header = dict(y)

    fibermap = header.pop("FIBERMAP")

    df = polars.DataFrame(fibermap)
    df = df.with_columns(polars.selectors.binary().cast(polars.String()))

    for key, value in header.items():
        try:
            header[key] = int(value)
        except ValueError:
            try:
                header[key] = float(value)
            except ValueError:
                pass

    return header, df.sort(["positionerId", "fiberType"])


def get_confSummaryS_file(file_: pathlib.Path):
    """Creates the ``confSummaryS`` path for a ``confSummary`` file."""

    root, rest = file_.name.split("-")

    return file_.with_name(f"{root}S-{rest}")


def get_new_files():
    """Returns a list of ``confSummary(F)`` files that need processing."""

    # TODO: there may be a faster way to do this.

    new_files: list[pathlib.Path] = []

    # List XXX directories.
    xxx_dirs = ROOT_DIR.glob("**/*XXX")

    # Create the list of directories to skip.
    skip_dirs = [ROOT_DIR / path for path in SKIP_DIRECTORIES]

    for xxx_dir in xxx_dirs:
        if xxx_dir in skip_dirs:
            continue

        files = list(xxx_dir.glob("**/confSummary*.par"))

        for file_ in files:
            root, _ = file_.name.split("-")

            # Skip confSummaryS files
            if root.endswith("S"):
                continue

            # Check if the associated confSummary(F)S file exists
            fileS = get_confSummaryS_file(file_)
            if fileS not in files:
                new_files.append(file_)

    return new_files


def get_jaeger_parquet_data(
    path: pathlib.Path,
    header: dict,
    df: polars.DataFrame,
    skies: polars.DataFrame,
) -> polars.DataFrame | None:
    """Returns the ``confSummaryS`` data using the Parquet file written by ``jaeger``.

    Uses the Parquet version of the ``confSummary`` file so that the data have the same
    schema, and nulls for missing values, as the files written by ``jaeger``.

    Parameters
    ----------
    path
        The path to the Yanny ``confSummary`` file.
    header
        The header of the Yanny file.
    df
        The fibermap from the Yanny file.
    skies
        The fibres that have been assigned a sky, with columns ``positionerId``,
        ``fiberType``, ``firstcarton``, ``program``, and ``category``.

    Returns
    -------
    data
        The data frame for the ``confSummaryS`` Parquet file, or `None` if the
        ``confSummary`` Parquet file does not exist or cannot be used.

    """

    parquet_path = path.with_suffix(".parquet")
    if not parquet_path.exists():
        return None

    keys = ["positionerId", "fiberType"]
    check_columns = [*keys, "assigned", "on_target"]

    try:
        data = polars.read_parquet(parquet_path)

        if "flavour" not in data.columns:
            raise ValueError("the file does not have a flavour column")

        # Check that the file matches the Yanny file, in case it is out of date.
        if (data["configuration_id"] != header["configuration_id"]).any():
            raise ValueError("the configuration_id does not match the Yanny file")

        if data.select(check_columns).sort(keys).rows() != (
            df.select(check_columns).sort(keys).rows()
        ):
            raise ValueError("the fibres do not match the Yanny file")

        flavour = path.name.split("-")[0].removeprefix("confSummary") + "S"

        return data.update(skies, on=keys, how="left").with_columns(
            flavour=polars.lit(flavour)
        )
    except Exception as ee:
        log.warning(f"Not using {parquet_path.name} to create the Parquet file: {ee}")
        return None


def process_file(
    path: pathlib.Path | str,
    database_uri: str = DATABASE_URI,
    overwrite: bool = False,
    create_parquet: bool = True,
):
    """Processes a ``confSummary`` to create the corresponding ``confSummaryS`` file.

    If the ``confSummaryS`` file is a link to ``path``, ``jaeger`` already assigned the
    skies when it wrote the summary file. In that case the file is not processed, even
    if ``overwrite=True``.

    """

    path = pathlib.Path(path)
    pathS = get_confSummaryS_file(path)

    if pathS.exists() and not overwrite:
        raise ValueError(f"{pathS!s} already exists. Use overwrite=True.")

    if pathS.is_symlink() and pathS.resolve() == path.resolve():
        log.info(f"{pathS.name} is a link to {path.name}. Skipping it.")
        return

    log.debug(f"Processing file {path.name} ...")

    header, df = read_confSummary(path)

    # Select only APOGEE fibres that are not on target.
    unassigned = df.filter(
        polars.col.assigned == 0,
        polars.col.on_target == 0,
        polars.col.fiberType == "APOGEE",
        polars.col.fiberId > 0,
        polars.col.ra >= 0,
        polars.col.dec > -999,
    )
    coords = unassigned.select(["ra", "dec"]).to_numpy()

    # Get the skies mask.
    if coords.size > 0:
        try:
            mask = is_valid_sky(
                coords,
                database_uri,
                catalogues=CATALOGUES,
                epoch=header["epoch"],
            )
        except Exception as ee:
            log.error(f"Error validating skies in {path.name}: {ee}")
            log.warning(f"A copy of {path.name} will be used as confSummaryS.")
            mask = numpy.zeros(coords.shape[0], dtype=bool)
    else:
        log.warning(f"No unassigned APOGEE fibers in {path.name}.")
        mask = numpy.array([], dtype=bool)

    # Limit unassigned to the columns we care about and replace the program
    # and category columns for valid skies.
    unassigned = unassigned.select(
        [
            "positionerId",
            "fiberType",
            "firstcarton",
            "program",
            "category",
        ]
    ).with_columns(
        firstcarton=polars.Series(numpy.where(mask, CARTON, unassigned["firstcarton"])),
        program=polars.Series(numpy.where(mask, "ops_sky", unassigned["program"])),
        category=polars.Series(numpy.where(mask, "sky_apogee", unassigned["category"])),
    )

    # Fibres to which we have assigned a sky.
    skies = unassigned.filter(polars.Series(numpy.asarray(mask, dtype=bool)))

    # Join back to the full fibermap df.
    df = df.join(unassigned, on=["positionerId", "fiberType"], how="left")

    df = df.with_columns(
        firstcarton=polars.coalesce(["firstcarton_right", "firstcarton"]),
        program=polars.coalesce(["program_right", "program"]),
        category=polars.coalesce(["category_right", "category"]),
    ).drop(["firstcarton_right", "program_right", "category_right"])

    # Write the new confSummaryS file.
    fibermap = Table.from_pandas(df.to_pandas())
    fibermap["mag"] = fibermap["mag"].astype(numpy.dtype(("f4", 5)))  # type: ignore

    # Write to a temporary directory and then move the files. This keeps any existing
    # files if something fails and, if the destination is a link, replaces the link
    # instead of overwriting the file it points to. The temporary files must have the
    # final name because the Yanny file includes it in its first line.
    parquet_file = pathS.with_suffix(".parquet")

    with tempfile.TemporaryDirectory(dir=pathS.parent, prefix=".tmp-") as tmp_dir:
        tmp_pathS = pathlib.Path(tmp_dir) / pathS.name
        tmp_parquet_file = pathlib.Path(tmp_dir) / parquet_file.name

        write_ndarray_to_yanny(
            str(tmp_pathS),
            [fibermap.filled()],
            structnames=["FIBERMAP"],
            hdr=header,
            enums={"fiberType": ("FIBERTYPE", ("BOSS", "APOGEE", "METROLOGY", "NONE"))},
        )

        if create_parquet:
            df_parquet = get_jaeger_parquet_data(path, header, df, skies)
            if df_parquet is None:
                header_columns = {kk: polars.lit(vv) for kk, vv in header.items()}
                df_parquet = df.with_columns(**header_columns)

            df_parquet.write_parquet(tmp_parquet_file)
            os.replace(tmp_parquet_file, parquet_file)

        os.replace(tmp_pathS, pathS)


def _process_file_wrapper(path: pathlib.Path, **kwargs):
    """Helper function to wrap `.process_file` in try-except."""

    try:
        return process_file(path, **kwargs)
    except Exception as ee:
        log.error(f"Error processing {path}: {ee}")


def process_summaries(
    database_uri: str = DATABASE_URI,
    n_cpus: int = 4,
    verbose: bool = False,
    create_parquet: bool = True,
):
    """Processes all the ``confSummary`` files in ``sdsscore``.

    Produces a list of ``confSummary`` and ``confSummaryF`` files without
    a corresponding ``confSummaryS`` file. For each of these files runs
    `.process_file` to generate the ``confSummaryS``. The process is parallelised
    using ``n_cpus`` CPUs.

    Parameters
    ----------
    database_uri
        The database URI to use for the sky queries.
    n_cpus
        The number of CPUs to use for parallel processing.
    verbose
        If :obj:`True`, will print progress information.
    create_parquet
        If :obj:`True`, will create a parquet file for each ``confSummaryS`` file.

    """

    log.set_level(logging.DEBUG if verbose else logging.INFO)
    log.sh.setLevel(logging.DEBUG if verbose else logging.INFO)

    log.info("Retrieving list of new confSummary files to process.")
    new_files = sorted(get_new_files())

    n_new = len(new_files)

    log.info(f"Found {n_new} new confSummary files to process.")

    if verbose:
        if n_new > 1000:
            log.debug("Too many new files to list.")
        else:
            log.debug("New files:")
            for file_ in new_files:
                log.debug(str(file_.name))

    log.info("Processing new files ...")

    partial_func = partial(
        _process_file_wrapper,
        database_uri=database_uri,
        create_parquet=create_parquet,
    )

    with multiprocessing.Pool(n_cpus) as pool:
        pool.map(partial_func, new_files)


def get_full_summary_path(file: str) -> pathlib.Path:
    """Returns the full path to a summary file given its basename."""

    SDSSCORE_DIR = os.getenv("SDSSCORE_DIR", None)
    if SDSSCORE_DIR is None:
        raise RuntimeError("SDSSCORE_DIR environment variable is not set.")

    if file.startswith("apo/summary_files/") or file.startswith("lco/summary_files/"):
        return (pathlib.Path(SDSSCORE_DIR) / file).absolute()

    match = re.search(r"(confSummary[F|S]*)-(\d+).par", file)
    if not match:
        raise ValueError(f"Cannot parse summary file name from {file}")

    flavour = match.group(1)
    conf_id = int(match.group(2))

    obs = "lco" if conf_id >= 1000000 else "apo"

    conf_xxx = (f"{conf_id:06d}")[0:-3] + "XXX"
    conf_xx = (f"{conf_id:06d}")[0:-2] + "XX"

    path = pathlib.Path(SDSSCORE_DIR) / obs / "summary_files" / conf_xxx / conf_xx
    file_path = path / f"{flavour}-{conf_id}.par"

    if not path.exists() or not file_path.exists():
        raise FileNotFoundError(f"Summary file {file_path} does not exist.")

    return file_path.absolute()


def rerun_summary_files(
    file_: str,
    database_uri: str = DATABASE_URI,
    create_parquet: bool = True,
):
    """Reruns the process to generate confSummary*S files.

    Parameters
    ----------
    file
        A file with a list of summary files paths to return. The paths can be relative
        to the `$SDSSCORE_DIR` or just the basename of the summary files.
    database_uri
        The database URI to use for the sky queries.
    create_parquet
        If :obj:`True`, will create a parquet file for each ``confSummaryS`` file.

    """

    files = map(get_full_summary_path, sorted(open(file_).read().splitlines()))

    for path in track(list(files), description="Rerunning summary files..."):
        process_file(
            path,
            database_uri=database_uri,
            overwrite=True,
            create_parquet=create_parquet,
        )


if __name__ == "__main__":
    process_summaries(verbose=True)
