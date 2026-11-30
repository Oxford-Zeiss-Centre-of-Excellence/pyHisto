# Jupyter notebooks

Exploratory notebooks from the first pyHisto release:

| Notebook | Topic |
|---|---|
| `01_image_io.ipynb` | Legacy CZI reading (`pyHisto.io`) |
| `02_stain_vector_estimation.ipynb` | Early stain-vector estimation experiments |
| `03_color_deconvolution.ipynb` | Colour deconvolution with histomicstk |

> **Note:** these notebooks use the **legacy** CZI readers, which return Zeiss
> Bgr24 data as BGR (a channel-order defect) and are being deprecated. New work
> should convert slides to OME-Zarr with tanoa and use `pyHisto.open_slide` and
> `pyHisto.stain` (see the user guide).

## Running them

Everything runs from the pixi environment of this repository:

```bash
pixi install          # once
pixi run jupyter      # JupyterLab on port 8888 (or: pixi run notebook)
```

Open the printed `http://127.0.0.1:8888/lab?token=...` URL in a browser, or
in VS Code choose *Select Kernel > Existing Jupyter Server* and paste it.
Port 8888 busy? Run `pixi run jupyter lab --port 8889` instead.
