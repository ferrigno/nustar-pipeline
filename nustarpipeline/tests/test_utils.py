import pytest
import numpy as np
import os
import nustarpipeline.utils as u
mylocation=os.getcwd()
data_folder = mylocation + '/data_tests/'
# All tests for the utils.py

# =======================================
#  utils.find_sudden_changes pytest

def read_data_for_find_sudden_changes(data_file):
    e,de,y,dy = np.genfromtxt(
        data_file, dtype = 'float', usecols = (0,1,2,3), skip_header = 1, delimiter = ' ',unpack = True
    )
    return e,de,y,dy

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

## =======================================
