import warnings

import warp as wp


def run_on_device(build, device: str | None = None):
    """Return ``build(device)``.

    If ``device`` is None, use the first CUDA device and fall back to the CPU
    when there is none or when it fails, e.g. because other programs have
    taken its memory. An explicitly requested device never falls back.
    """
    wp.init()
    if device is not None:
        return build(device)
    if wp.get_cuda_device_count() > 0:
        try:
            return build("cuda:0")
        except RuntimeError as e:
            warnings.warn(f"GPU failed ({e}); using the CPU instead, which is slower.", stacklevel=4)
    return build("cpu")
