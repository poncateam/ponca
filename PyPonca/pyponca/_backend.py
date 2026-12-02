#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
#
import importlib

AUTO = "auto"
DLPACK = "dlpack"

# We need something to distinguish between "auto" and "not given": this is it :) 
_UNSET = object()

# Global variable to store current backend
pyponca_backend = AUTO

# DLPack device types
_kDLCPU = 1
_kDLCUDA = 2
_kDLCUDAHost = 3
_kDLROCM = 10
_kDLROCMHost = 11
_kDLCUDAManaged = 13

_DEVICE_NAMES = {
    _kDLCPU: "CPU", _kDLCUDA: "CUDA", _kDLCUDAHost: "CUDA host", _kDLROCM: "ROCm",
    _kDLROCMHost: "ROCm host", _kDLCUDAManaged: "CUDA managed",
}

# Maps what "our backend names", to the actual names, the conversion function and the device they support
_BACKENDS = {
    "numpy": ("numpy", "from_dlpack", {_kDLCPU, _kDLCUDAHost, _kDLROCMHost}),
    "torch": ("torch", "from_dlpack", {_kDLCPU, _kDLCUDA, _kDLCUDAHost, _kDLROCM, _kDLCUDAManaged}),
    "jax":   ("jax.numpy", "from_dlpack", {_kDLCPU, _kDLCUDA, _kDLROCM}),
    "cupy":  ("cupy", "from_dlpack", {_kDLCUDA, _kDLCUDAManaged}),
    DLPACK:  (None, None, None),
}

# Some libs may use sublib to describe their tensors. Maps those name to the one in _BACKENDS
_MODULE_TO_BACKEND = {"numpy": "numpy", "torch": "torch", "jax": "jax", "jaxlib": "jax", "cupy": "cupy"}


def _check(name):
    """ Validates a backend name. None is an alias of "dlpack" """
    if name is None:
        return DLPACK
    if name != AUTO and name not in _BACKENDS:
        raise ValueError(f"Unknown backend {name!r}, expected one of "
                         f"{sorted([AUTO, *_BACKENDS])} or None")
    return name


def set_backend(name):
    """
        Sets the backend used to return arrays
    """
    global pyponca_backend
    pyponca_backend = _check(name)


def get_backend():
    """ Returns the current backend"""
    return pyponca_backend


def infer_backend(*objs):
    """
        Returns the backend of the first object coming from a supported array library
    """
    for obj in objs:
        if obj is None:
            continue

        # Jax can be jax.numpy, so we extract the "jax" part here...
        # It can also be jaxlib...
        root = type(obj).__module__.partition(".")[0] 
        if root in _MODULE_TO_BACKEND:
            return _MODULE_TO_BACKEND[root]
    return None


def resolve(explicit=_UNSET, inferred=None):
    """ Returns the backend to use depending on what is given locally, inferred of given globally"""

    # Explicit > Globally set > inferred > fallback to DLPACK
    if explicit is not _UNSET:
        name = _check(explicit)
        if name != AUTO:
            return name
    else:
        name = pyponca_backend
        if name != AUTO:
            return name
    return inferred or DLPACK


def check_device(name, device_type, device_id=0):
    """
        Raises a DeviceError if arrays stored on device_type can not be converted to the backend
    """
    accepted = _BACKENDS[name][2]
    if accepted is None or int(device_type) in accepted:
        return
    device = _DEVICE_NAMES.get(int(device_type), f"device type {int(device_type)}")
    alternatives = sorted(b for b, (_, _, acc) in _BACKENDS.items()
                          if b != name and (acc is None or int(device_type) in acc))
    raise RuntimeError(
        f"Results are stored on {device} (device {int(device_id)}), which the {name!r} backend can not "
        f"access. Use one of {alternatives} (e.g. `backend='dlpack'`, or `pyponca.set_backend(...)`), or move "
        f"the data with toDevice before computing.")


def convert(array, name):
    """Converts a DLPack array of the binding to the backend `name`"""
    if name == DLPACK:
        return array
    check_device(name, *array.__dlpack_device__())
    module, function, _ = _BACKENDS[name]
    try:
        lib = importlib.import_module(module)
    except ImportError as e:
        raise ImportError(f"The {name!r} backend requires {module.partition('.')[0]} to be installed") from e
    return getattr(lib, function)(array)


def convert_output(value, name):
    """Converts every DLPack array of value (an array, or a list / tuple of arrays), and leaves anything else"""
    if hasattr(value, "__dlpack__"):
        return convert(value, name)
    if isinstance(value, (list, tuple)):
        return type(value)(convert_output(v, name) for v in value)
    return value
