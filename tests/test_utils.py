import pytest
import numpy as np
import os
import nustarpipeline.utils as u
mylocation=os.getcwd()
data_folder = mylocation + '/data_tests/'
# All tests for the utils.py
# In order to test only a specific function: pytest test_mod.py::test_func

# =======================================
# utils.find_sudden_changes pytest

def read_data_for_find_sudden_changes(data_file):
    e,de,y,dy = np.genfromtxt(
        data_file, dtype = 'float', usecols = (0,1,2,3), skip_header = 1, delimiter = ' ',unpack = True
    )
    return e,de,y,dy

#Testing output
@pytest.mark.parametrize('p0', [1e-5,0.01,0.1,1,10])
@pytest.mark.parametrize('logscale_e', [True, False])
@pytest.mark.parametrize('use_ncp_prior', [True, False])
@pytest.mark.parametrize('poly_detrend', [True, False])
def test_outputs(p0,logscale_e,use_ncp_prior,poly_detrend):
    data_changes_test = data_folder + 'data_pytest_find_sudden_changes.dat'
    e,de,y,dy = read_data_for_find_sudden_changes(data_changes_test)
    try:
        result = u.find_sudden_changes(e,y,de,dy)
        assert isinstance(result, np.ndarray)  # Check if the result is an array
        assert len(result) > 0  # Check if the result is not empty
    except Exception as e:
        pytest.fail(f"find_sudden_changes raised an exception: {e}")

# Testing if for p = 0.1 and no detrending, it can find the most obvious discontinuities of the specific data file
def test_discontinuities():
    data_changes_test = data_folder + 'data_pytest_find_sudden_changes.dat'
    e,de,y,dy = read_data_for_find_sudden_changes(data_changes_test)
    points = [0.,16.5,34.5,50.]
    try:
        result = u.find_sudden_changes(e,y,de,dy)
        assert np.all(np.isin(points, result))
    except Exception as e:
        pytest.fail(f"find_sudden_changes raised an exception: {e}")


# =======================================
