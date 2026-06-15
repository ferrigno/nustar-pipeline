#!/usr/bin/env python
# coding: utf-8

# ## Pulse profile analysis
# parameters

# In[1]:


#General 
source : str = '' # http://odahub.io/ontology#AstrophysicalObject
output_dir_figures_name : str = '' # Output folder, it will be complemented by a time tag
read_values : bool = True # Whether it should try to read the values present on disk

# Rebinning options and matrix setup

only_pulsed : bool = True # To use only the pulsed signal to set the minimum S/N
use_counts : bool = True # if sing counts for rebinning (laternative is rate)
flip : bool = True # If true it starts rebinning from the highest energy


n_high_bins_to_exclude : int = 0 # number of high-energy bins to exclude (from the highest)



#utils

hm_steps : int = 6000 # number of steps of the MCMC chain

### Parameters





#imports
import numpy as np
from astropy.table import Table
import matplotlib.pyplot as plt
from scipy.stats import norm
import shutil
import os, sys
from astroquery.simbad import Simbad
from astropy import units as u
from astropy.coordinates import SkyCoord
from importlib import reload
from astropy.io import fits as pf
from nustarpipeline import process, utils, plotting
import pyxmmsas as pysas
import hratio
from scipy import interpolate
import json
from datetime import datetime
import logging
from time import gmtime, strftime

from numpy import random

method_calc_rms = "counts"


read_values = False


source = "4U 1901+03"
threshold_p_value = 0.05
recompute_matrixes = True
run_nustar_tasks = False
rerun_nustar_pipeline = False

#output_dir_figures_name : str = 'prova_per_feline'
 #[[128, 3], [64, 5], [16, 5]]
nbins = sys.argv[1]
nbins = int(nbins)
min_sn_matrix = sys.argv[2]
min_sn_matrix = float(min_sn_matrix)
output_dir_figures_name : str = 'WindowCorr_3'+str(nbins)+'_SNR_'+str(min_sn_matrix)




# ### logging

file_handler = logging.FileHandler(filename='Explore_%s.log' % (strftime("%Y-%m-%dT%H:%M:%S", gmtime())))
stdout_handler = logging.StreamHandler(sys.stdout)
handlers = [file_handler] #stdout_handler, 

logging.basicConfig(level=logging.INFO, format=' %(levelname)s - %(message)s', handlers=handlers)
logging.getLogger('').addHandler(logging.StreamHandler())


now = datetime.now().strftime("%Y_%m_%d_%H_%M_%S")
mylocation=os.getcwd()
print('mylocation = ' + mylocation)
obsid=mylocation.split('/')[-1]
print('OBSID: '+ obsid)


if os.path.isdir(output_dir_figures_name):
    print('folder \'%s\' exist' % output_dir_figures_name)
else:
    os.makedirs(output_dir_figures_name)

output_dir_figures = mylocation+'/'+output_dir_figures_name


output_dictionary_name = source.replace(' ', '_').replace('+','p').replace('/','') + '_'+obsid+f'_matrix_analysis.json'



if os.path.isfile(output_dir_figures+'/'+output_dictionary_name):
    with open(output_dictionary_name, 'r') as fo:
        output_dictionary = json.load(fo)
else:
    output_dictionary = {}
    
    
output_dictionary.update({'OBSID': obsid,
                         'source' : source,
                         'Nbins': nbins,
                         'min_sn' : min_sn_matrix,
                           })
                           
output_dictionary.update({'moving correlation changes [keV]':{'corr': ' ', 'lags': ''}})
output_dictionary.update({'wrt Erange changes':{'template E': ' '  , 'corr': ' ', 'lags': ''}})

reload(utils)
os.chdir(mylocation+'/obs_lc')

e_min_orig, e_max_orig, pp_orig, dpp_orig, pp_orig_back, dpp_orig_back = utils.read_and_sum_matrixes('E', -1,
                                                                        use_counts=use_counts,
                                                                        subtract_background=(not use_counts)
                                                                        , nbins=nbins)
                                                                        
                                                                        
os.chdir(mylocation)

e_min, e_max, pp, dpp, pp_back, dpp_back = utils.rebin_matrix(e_min_orig, e_max_orig, pp_orig, dpp_orig,
                                          min_sn_matrix,
                                              only_pulsed=only_pulsed, use_counts=use_counts,
                                           background_matrix=(pp_orig_back, dpp_orig_back), flip = flip)
                                           
                                           



dat_file_extension = '.dat'
ee_pulsed, dee_pulsed, pulsed_frac, dpulsed_frac = utils.get_pulsed_fraction(e_min, e_max, pp, dpp,
                        method_calc_rms=method_calc_rms,
                        output_file=output_dir_figures+'/pf'+ dat_file_extension,
                        read_pf=True,
                        pp_back=pp_back, dpp_back=dpp_back, n_harms=1, verbose=False, level=5e-2,
                        use_poisson=True, statistics='cstat', plot=False, trimmed_limits =0.1)



ind_selected = np.where(ee_pulsed <= 70)[0]
 
window = 3
 
lag_m, lag_error_m, correlation_m, correlation_error_m = \
    utils.get_cross_correlation_with_error(pp[ind_selected,:], 
                                           dpp[ind_selected,: ],
                                           ee_pulsed=ee_pulsed[ind_selected],
                                           dee_pulsed=dee_pulsed[ind_selected], 
                                           margin=0.2, n_to_fit=3, 
                                           title=source+ ' ' + obsid,
                                           stem =output_dir_figures+'/%s_%s' % (source.replace(' ','_'),obsid),
                                           output_file=output_dir_figures+'/lags_corrs_window'+str(window) + dat_file_extension, method = 'window',
                                           window = window)


if False:
    debug_indexes = np.where(lag_error > 0.05)[0]
    if len(debug_indexes>0):
        lag_m, lag_error_m, correlation_m, correlation_error_m = utils.get_cross_correlation_with_error(pp[ind_selected,:], dpp[ind_selected,: ],ee_pulsed=ee_pulsed[ind_selected],dee_pulsed=dee_pulsed[ind_selected], margin=0.2, n_to_fit=3, title=source+ ' ' + obsid,stem =output_dir_figures+'/%s_%s' % (source.replace(' ','_'),obsid),output_file=output_dir_figures+'/lags_corrs_window'+str(window) + dat_file_extension, debug_indexes = debug_indexes, method = 'window', window = window)
        




