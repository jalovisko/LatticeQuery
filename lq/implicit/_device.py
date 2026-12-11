import warp as wp

_initialised = False


def resolve_device(device: str | None = None) -> str:
    """Return ``device`` or, if None, the first CUDA device (CPU fallback)."""
    global _initialised
    if not _initialised:
        wp.init()
        _initialised = True
    if device is not None:
        return device
    return "cuda:0" if wp.get_cuda_device_count() > 0 else "cpu"
