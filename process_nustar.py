#!/usr/bin/env python
#

import sys
import os
from time import gmtime, strftime
import subprocess
import glob

import argparse

help=sys.argv[0]+'\n'
help+='\n'
help+='Process Nustar repository and extracts only LC and image or also spectrum with background\n'



parser = argparse.ArgumentParser(description='Process Nustar Data',formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument('OBSID', metavar='obsid', type=str, nargs=1, help='OBSID in the Repository folder')
parser.add_argument("RA", metavar='ra',nargs=1,help="RA of the source", type=float)
parser.add_argument("Dec", metavar='dec', nargs=1, help="Dec of the source", type=float)
parser.add_argument('outdir', metavar='outdir', type=str, nargs=1, help='output folder base name (to be appended with _pipeline, _lc, or _spec')


parser.add_argument("--pipeline", help="Run pipeline", action='store_true')
parser.add_argument("--spec", help="Run spectral extraction", action='store_true')
parser.add_argument("--lightcurve", help="Run light curve extraction", action='store_true')

parser.add_argument("--no-ds9", help="Avoid ds9 display", action='store_true')

parser.add_argument("--usergti", help="User defined GTIs", type=str, default='none')

parser.add_argument("--timebin", help="timebin for LC (s)", type=float, default=100)

parser.add_argument("--eMin", help="minimum energy (keV) for LC", type=float, default=3)
parser.add_argument("--eMax", help="maximum energy (keV) for LC", type=float, default=30)

parser.add_argument("--repository", help='Location of the repository', type=str, default='/gpfs0/ferrigno/NuSTAR/Repository')

def get_latest_file(path, *paths):
    #"""Returns the name of the latest (most recent) file 
    #of the joined path(s)"""
    fullpath = os.path.join(path, *paths)
    files = glob.glob(fullpath)  # You may use iglob in Python3
    if not files:                # I prefer using the negation
        return None                      # because it behaves like a shortcut
    latest_file = max(files, key=os.path.getctime)
    _, filename = os.path.split(latest_file)
    return filename

def get_channel(e):
	#gets the PI channel from energy scale
	#http://heasarc.gsfc.nasa.gov/docs/nustar/nustar_faq.html#pi_to_energy

	return int((e-1.6)/0.04)

def prepare_outdir(outdir):

	#Creates outdir and pfiles directory
	#sets pfiles in there
	#return name of the logfile
	if (not os.path.isdir(outdir)):
		os.makedirs(outdir)

	if (not os.path.isdir(os.path.join(outdir, "pfiles"))):
		os.makedirs(os.path.join(outdir, "pfiles"))

	old_pfiles=os.environ["PFILES"]
	tmp=old_pfiles.split(";")
	sys_pfiles=tmp[-1]

	os.environ["PFILES"]=os.path.join(os.getcwd(),os.path.join(outdir, "pfiles"))+";"+sys_pfiles
	print("PFILES = "+os.environ["PFILES"])

	time_stamp=strftime("%Y-%m-%dT%H:%M:%S", gmtime())
	return outdir+"/logfile_"+time_stamp+".txt"


def run(cmd,logfile,verbose=False,silent=False):
	logfile.write("------------------------------------------------------------------------------------------------\n")
	logfile.write("**** running %s ****\n"%cmd)
	if silent==False:
		print("\n------------------------------------------------------------------------------------------------")
		print("running ", cmd)

	out=subprocess.call(cmd, stdout=logfile, stderr=logfile, shell=True)

	logfile.write("------------------------------------------------------------------------------------------------\n")

	if verbose==True:
		print("Command '%s' finished with exit value %d"%(cmd,out))

	if silent==False:
		print("------------------------------------------------------------------------------------------------\n")

	return out

if len(sys.argv) == 1:
	parser.print_help()
	print(help)
	sys.exit(1)


args = parser.parse_args()


#repository_location='/gpfs0/ferrigno/NuSTAR/Repository'
repository_location=args.repository
if (not os.path.isdir(repository_location)):
	print("The repository location you specified does not exist "+repository_location)
	sys.exit(1)

PID=os.getpid()
print("------------------------------------------------------------------------------------------------")
print(" PID of the process ", PID)
print(" kill -9 -%d  to kill current proc and children"%PID)
print("------------------------------------------------------------------------------------------------")

obsid=args.OBSID[0]
outdir_base=args.outdir[0]
ra_src=args.RA[0]
dec_src=args.Dec[0]
pipeline_flag=args.pipeline
lc_flag=args.lightcurve
spec_flag=args.spec
ds9_flag=args.no_ds9


if (not os.path.isdir(repository_location+"/"+obsid)):
	print("The obsid you specified ("+obsid+") does not exist in the repository "+repository_location)
	sys.exit(1)

print("Processing OBSID %s for RA=%f Dec=%f with outdir base %s"%(obsid, ra_src, dec_src, outdir_base))
print("Pipeline flag %r"%(pipeline_flag))
print("Spectrum flag %r"%(spec_flag))
print("Lightcurve flag %r"%(lc_flag))

user_gti_file=args.usergti

outdir_pipeline=outdir_base+"_pipeline"

def write_region(fname, ra, dec,src_flag):
	
	ff=open(fname,'w')
	ff.write("global color=green dashlist=8 3 width=1 font=\"helvetica 10 normal roman\" select=1 highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 include=1 source=1\nfk5\n")
	if src_flag:
		ff.write("circle(%.4f,%.4f,120\")"%(ra,dec))
	else:
		#This is just a guess
		ra_deg=float(ra)-0.14
		dec_deg=float(dec)-0.08
		ff.write("circle(%.4f,%.4f,120\")"%(ra_deg,dec_deg))
		
	ff.close()


if pipeline_flag:
	logfile_name=prepare_outdir(outdir_pipeline)
	logfile=open(logfile_name,'w')
	print("writing output to log file: %s"%logfile_name)
   
	cmd="nupipeline indir="+repository_location+"/"+obsid+" steminputs=nu"+obsid+" obsmode=Science outdir="+outdir_pipeline

	run(cmd,logfile,verbose=True)
	logfile.close()


if lc_flag:

	import shutil
	if not os.path.isdir(outdir_pipeline):
		print("You need to have processed the pipeline before light curve extraction. Folder %s does not exist"%(outdir_pipeline))
		sys.exit(1) 
	outdir=outdir_base+"_lc"
	logfile_name=prepare_outdir(outdir)
	logfile=open(logfile_name,'w')
	print("writing output to log file: %s"%logfile_name)

	##searh clock file
	latest_clock=get_latest_file(repository_location+"/clock/*")

	t_bin=args.timebin
	e_min=args.eMin
	e_max=args.eMax

	ch_min=get_channel(e_min)
	ch_max=get_channel(e_max)
	logfile.write("Energy scale E = Channel Number * 0.04 keV + 1.6 keV\n")
	logfile.write("E_min=%f E_max=%f t_bin=%f ch_min=%d ch_max=%d\n"%(e_min,e_max,t_bin,ch_min,ch_max))

	src_region=outdir+"/sourceA.reg"
	if(not os.path.isfile(src_region)):
		write_region(src_region,ra_src,dec_src,True)

	bkg_region=outdir+"/backgroundA.reg"
	if(not os.path.isfile(bkg_region)):
		spec_bkg=outdir_base+"_spec/backgroundA.reg"
		if ( os.path.isfile(spec_bkg)):
			shutil.copy(spec_bkg, bkg_region)
		else:
			write_region(bkg_region,ra_src,dec_src,False)


	cmd="nuproducts indir="+outdir_pipeline+" instrument=FPMA steminputs=nu"+obsid+" stemout=FPMA_%.1f_%.1f outdir="%(e_min,e_max)+outdir
	cmd+=" srcregionfile="+src_region+" bkgextract=yes runbackscale=no binsize=%f pilow=%d pihigh=%d barycorr=yes"%(t_bin,ch_min,ch_max)
	cmd+=" orbitfile="+repository_location+"/"+obsid+"/auxil/nu"+obsid+"_orb.fits.gz cleanup=no srcra_barycorr=%f"%(ra_src)
	cmd+=" srcdec_barycorr=%f"%(dec_src)+" bkglcfile=DEFAULT bkgregionfile="+bkg_region+" runmkarf=no runmkrmf=no phafile=NONE imagefile=NONE"
	#print("My latest clock is " + latest_clock)
	if latest_clock != None:
		cmd+=" clockfile=\""+repository_location+"/clock/"+latest_clock+"\""

	if user_gti_file != 'none':
		cmd+=" usrgtifile="+user_gti_file+" usrgtibarycorr=yes"

	run(cmd,logfile,verbose=True)

	src_region=outdir+"/sourceB.reg"
	if(not os.path.isfile(src_region)):
		write_region(src_region,ra_src,dec_src,True)

	bkg_region=outdir+"/backgroundB.reg"
	if(not os.path.isfile(bkg_region)):
		spec_bkg=outdir_base+"_spec/backgroundB.reg"
		if ( os.path.isfile(spec_bkg)):
			shutil.copy(spec_bkg, bkg_region)
		else:
			write_region(bkg_region,ra_src,dec_src,False)


	cmd="nuproducts indir="+outdir_pipeline+" instrument=FPMB steminputs=nu"+obsid+" stemout=FPMB_%.1f_%.1f outdir="%(e_min,e_max)+outdir
	cmd+=" srcregionfile="+src_region+" bkgextract=yes runbackscale=no binsize=%f pilow=%d pihigh=%d barycorr=yes"%(t_bin,ch_min,ch_max)
	cmd+=" orbitfile="+repository_location+"/"+obsid+"/auxil/nu"+obsid+"_orb.fits.gz cleanup=no srcra_barycorr=%f"%(ra_src)
	cmd+=" srcdec_barycorr=%f"%(dec_src)+" bkglcfile=DEFAULT bkgregionfile="+bkg_region+" runmkarf=no runmkrmf=no phafile=NONE imagefile=NONE"
	if latest_clock != None:
		cmd+=" clockfile=\""+repository_location+"/clock/"+latest_clock+"\""


	if user_gti_file != 'none':
		cmd+=" usrgtifile="+user_gti_file+" usrgtibarycorr=yes"

	run(cmd,logfile,verbose=True)


	logfile.close()
	

if spec_flag:
	if not os.path.isdir(outdir_pipeline):
		print("You need to have processed the pipeline before spectral extraction. Folder %s does not exist"%(outdir_pipeline))
		sys.exit(1)
	outdir=outdir_base+"_spec"
	logfile_name=prepare_outdir(outdir)

	src_regionA=outdir+"/sourceA.reg"
	if(not os.path.isfile(src_regionA)):
		write_region(src_regionA,ra_src,dec_src,True)
	src_regionB=outdir+"/sourceB.reg"
	if(not os.path.isfile(src_regionB)):
		write_region(src_regionB,ra_src,dec_src,True)
	bkg_regionA=outdir+"/backgroundA.reg"
	if(not os.path.isfile(bkg_regionA)):
		write_region(bkg_regionA,ra_src,dec_src,False)
	bkg_regionB=outdir+"/backgroundB.reg"
	if(not os.path.isfile(bkg_regionB)):
		write_region(bkg_regionB,ra_src,dec_src,False)

	logfile=open(logfile_name,'w')
	print("writing output to log file: %s"%logfile_name)
        
	if not ds9_flag:
		print("Please check the regions for FPMA")
		cmd="ds9 -scale log "+outdir_pipeline+"/nu"+obsid+"A01_cl.evt -regions "+src_regionA+" -regions "+bkg_regionA
		run(cmd,logfile)
		print("Please check the regions for FPMB")
		cmd="ds9 -scale log "+outdir_pipeline+"/nu"+obsid+"B01_cl.evt -regions "+src_regionB+" -regions "+bkg_regionB
		run(cmd,logfile)
            
	print("Have you checked properly the region files?(y/Y will continue the processing any other key stop it)")
	ans=input("Please enter the key: ...")
	if (not (ans == 'y')) and (not (ans == 'Y')):
		print("Exit processing")
		sys.exit(1)

	cmd="nuproducts indir="+outdir_pipeline+" instrument=FPMA steminputs=nu"+obsid+" stemout=FPMA outdir="+outdir
	cmd+=" srcregionfile="+src_regionA+" bkgregionfile="+bkg_regionA+" bkgextract=yes runbackscale=yes cleanup=yes "
	cmd+=" lcfile=NONE bkglcfile=NONE runmkarf=yes runmkrmf=yes imagefile=NONE"

	if user_gti_file != 'none':
		cmd+=" usrgtifile="+user_gti_file+" usrgtibarycorr=no"

	run(cmd,logfile,verbose=True)

	cmd="nuproducts indir="+outdir_pipeline+" instrument=FPMB steminputs=nu"+obsid+" stemout=FPMB outdir="+outdir
	cmd+=" srcregionfile="+src_regionB+" bkgregionfile="+bkg_regionB+" bkgextract=yes runbackscale=yes cleanup=yes "
	cmd+=" lcfile=NONE bkglcfile=NONE runmkarf=yes runmkrmf=yes usrgtibarycorr=no imagefile=NONE"

	if user_gti_file != 'none':
		cmd+=" usrgtifile="+user_gti_file+" usrgtibarycorr=no"


	run(cmd,logfile,verbose=True)


	cmd=os.environ['HOME']+"/Soft/optimal-binning/optimal_binning.py "+outdir+"/FPMA_sr.pha -b "+outdir+"/FPMA_bk.pha -r "+outdir+"/FPMA_sr.rmf -a "+outdir+"/FPMA_sr.arf -e 3 -E 78"
	run(cmd,logfile,verbose=True)

	cmd=os.environ['HOME']+"/Soft/optimal-binning/optimal_binning.py "+outdir+"/FPMB_sr.pha -b "+outdir+"/FPMB_bk.pha -r "+outdir+"/FPMB_sr.rmf -a "+outdir+"/FPMB_sr.arf -e 3 -E 78"
	run(cmd,logfile,verbose=True)


	logfile.close()

