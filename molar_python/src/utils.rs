use molar::prelude::*;
use numpy::{
    ndarray::{Array2, ShapeBuilder}, npyffi, IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1,
    ToNpyDims, PY_ARRAY_API,
};
use pyo3::prelude::*;
use std::ffi::c_void;

use crate::topology_state::StatePy;

pub(crate) fn to_py_value_err<E: std::fmt::Display>(e: E) -> pyo3::PyErr {
    pyo3::exceptions::PyValueError::new_err(e.to_string())
}

pub(crate) fn to_py_io_err<E: std::fmt::Display>(e: E) -> pyo3::PyErr {
    pyo3::exceptions::PyIOError::new_err(e.to_string())
}

pub(crate) fn to_py_runtime_err<E: std::fmt::Display>(e: E) -> pyo3::PyErr {
    pyo3::exceptions::PyRuntimeError::new_err(e.to_string())
}

/// Parse a force-field name (case-insensitive) into an [`molar_ff::FFType`].
pub(crate) fn parse_ff(name: &str) -> PyResult<molar_ff::FFType> {
    match name.to_ascii_lowercase().as_str() {
        "gaff" => Ok(molar_ff::FFType::Gaff),
        "gaff2" => Ok(molar_ff::FFType::Gaff2),
        other => Err(pyo3::exceptions::PyValueError::new_err(format!(
            "unknown force field '{other}' (expected 'gaff' or 'gaff2')"
        ))),
    }
}

/// Parse a charge-model name (case-insensitive) into a [`molar_ff::ChargeModel`].
pub(crate) fn parse_charge_model(name: &str) -> PyResult<molar_ff::ChargeModel> {
    match name.to_ascii_lowercase().as_str() {
        "espaloma" => Ok(molar_ff::ChargeModel::Espaloma),
        other => Err(pyo3::exceptions::PyValueError::new_err(format!(
            "unknown charge model '{other}' (expected 'espaloma')"
        ))),
    }
}

// Constructs PyArray backed by existing Pos data.
pub(crate) unsafe fn map_pyarray_to_pos<'py>(
    st: &Bound<'py,StatePy>,
    id: usize,
) -> Bound<'py, PyArray1<Float>> {
    use numpy::Element;
    use numpy::PyArrayDescrMethods;

    let py = st.py();
    let mut dims = numpy::ndarray::Dim(3);

    unsafe {
        let ptr = PY_ARRAY_API.PyArray_NewFromDescr(
            py,
            npyffi::get_type_object(py, npyffi::NpyTypes::PyArray_Type),
            Float::get_dtype(py).into_dtype_ptr(),
            dims.ndim_cint(),
            dims.as_dims_ptr(),
            std::ptr::null_mut(), // no strides
            st.get().inner_mut().coords.as_mut_ptr().add(id) as *mut c_void, // data
            npyffi::NPY_ARRAY_WRITEABLE
                | npyffi::NPY_ARRAY_ALIGNED
                | npyffi::NPY_ARRAY_C_CONTIGUOUS, // flag
            std::ptr::null_mut(), // obj
        );

        // IMPORTANT: SetBaseObject steals a reference to `base`.
        // So we must INCREF first and NOT INCREF after.
        pyo3::ffi::Py_IncRef(st.as_ptr());
        PY_ARRAY_API.PyArray_SetBaseObject(py, ptr.cast(), st.as_ptr());

        // Turn raw pointer into a Bound<PyArray1<Float>>
        let any = Bound::from_owned_ptr(py, ptr.cast::<pyo3::ffi::PyObject>());
        any.cast_into::<PyArray1<Float>>().unwrap()
    }
}

// Constructs read-only PyArray backed by existing Pos data.
pub(crate) fn map_const_pyarray_to_vec3<'py>(
    py: Python<'py>,
    data: &Vector3f,
    parent: &Bound<'py, PyAny>,
) -> *mut npyffi::PyArrayObject {
    use numpy::Element;
    use numpy::PyArrayDescrMethods;

    let mut dims = numpy::ndarray::Dim(3);

    unsafe {
        let ptr = PY_ARRAY_API.PyArray_NewFromDescr(
            py,
            npyffi::get_type_object(py, npyffi::NpyTypes::PyArray_Type),
            Float::get_dtype(py).into_dtype_ptr(),
            dims.ndim_cint(),
            dims.as_dims_ptr(),
            std::ptr::null_mut(),         // no strides
            data.as_ptr() as *mut c_void, // data
            0,                            // no writable flag
            std::ptr::null_mut(),         // obj
        );

        // The following mangling with the ref counting is deduced by
        // tries and errors and seems to work correctly and keeps the parnet object alive
        // until any of the referencing PyArray objects is alive.

        // We set the parent as a base object of the PyArray to link them together.
        PY_ARRAY_API.PyArray_SetBaseObject(py, ptr.cast(), parent.as_ptr());
        // Increase reference count of parent object since
        // our PyArray is now referencing it!
        pyo3::ffi::Py_IncRef(parent.as_ptr());
        ptr.cast()
    }
}

/// Read three components in logical order, including strided NumPy views.
pub(crate) fn vector3(arr: &PyReadonlyArray1<'_, Float>) -> PyResult<Vector3f> {
    let v = arr.as_array();
    if v.len() != 3 {
        return Err(pyo3::exceptions::PyValueError::new_err("expected a length-3 vector"));
    }
    Ok(Vector3f::new(v[0], v[1], v[2]))
}

pub(crate) fn clone_vec_to_pyarray1<'py>(
    v: &Vector3f,
    py: Python<'py>,
) -> Bound<'py, PyArray1<Float>> {
    PyArray1::from_slice(py, v.as_slice())
}

/// Keep the column-major layout of box vectors and principal axes.
pub(crate) fn matrix_to_pyarray<'py>(
    matrix: &Matrix3f,
    py: Python<'py>,
) -> Bound<'py, PyArray2<Float>> {
    Array2::from_shape_fn((3, 3).f(), |index| matrix[index]).into_pyarray(py)
}
