# `pyHisto` (top level)

```python
import pyHisto as histo
```

The top level re-exports the objects you need most and the `stain`
subpackage. Importing it loads NumPy only; heavy legacy modules are imported
only when used.

| Name | What it is |
|---|---|
| `histo.open_slide` | Open an OME-Zarr store or array as a [`Slide`](slide.md) |
| `histo.Slide` | Lazy true-RGB multi-resolution slide |
| `histo.StainMatrix` | Named unit stain vectors ([`pyHisto.stain`](stain.md#pyHisto.stain.matrix.StainMatrix)) |
| `histo.stain` | Stain estimation, sampling, calibration and [QC](stain-qc.md) |
| `histo.__version__` | Installed version |

::: pyHisto
    options:
      show_root_heading: false
      members: false
