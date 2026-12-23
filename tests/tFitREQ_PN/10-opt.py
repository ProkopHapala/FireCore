#!/usr/bin/python

import sys
import numpy as np
import os
import argparse
from pyBall import FitREQ_PN as fit

parser = argparse.ArgumentParser(description="Fit model parameters to reproduce 2D energy surfaces from multiple .xyz files")
# setVerbosity
parser.add_argument("--verbosity",          type=int, default=2, help="Verbosity for FitREQ")
parser.add_argument("--idebug",             type=int, default=1, help="Flag for debug")
parser.add_argument("--printdofs",          type=int, default=1, help="Set PrintDOFs")
parser.add_argument("--printfdofs",         type=int, default=1, help="Set PrintfDOFs")
parser.add_argument("--printbeforreg",      type=int, default=0, help="Set PrintBeforReg")
parser.add_argument("--printafterreg",      type=int, default=0, help="Set PrintAfterReg")
parser.add_argument("--printoverrepulsive", type=int, default=0, help="Set PrintOverRepulsive")
# setModel
parser.add_argument("--ivdw",    type=int,   default=4,   help="Set ivdW (0=no vdW, 1=LJ, 2=LJr8, 3=LJr9, 4=Morse, 5=Buck")
parser.add_argument("--icoul",   type=int,   default=1,   help="Set iCoul (0=no Coul, 1=point charges, ...")
parser.add_argument("--ihbond",  type=int,   default=0,   help="Set iHBond (0=no HBond correction, 1=H1 correction, 2=H2 correction, 3=H1 and H2 correction")
parser.add_argument("--epairs",  type=int,   default=1,   help="Enable/disable Epair terms (it applies both when loading XYZ and when calculating interactions)")
parser.add_argument("--iepairs", type=int,   default=0,   help="Set iEpairs (0=no interaction, 1=SR, 2=SR2, 3=SR3, 4=SR4, 5=SR5, 6=SR6, 7=SR7, 8=SR8)")
parser.add_argument("--lepairs", type=float, default=0.5, help="Set distance of Epairs from host atom")
parser.add_argument("--bpn",     type=int,   default=1,   help="Set boolean for PN functions")
parser.add_argument("--kmorse",  type=float, default=1.8, help="Set curvature of Morse potential")
parser.add_argument("--srcut",   type=float, default=1.0, help="Length of Epair interaction in SR")
parser.add_argument("--sr4n",    type=int,   default=2,   help="Order of polynomial of Epair interaction in SR4")
parser.add_argument("--sr4m",    type=int,   default=2,   help="Order of polynomial of Epair interaction in SR4")
parser.add_argument("--svdw",    type=float, default=1.0, help="Strength of vdW interaction")
parser.add_argument("--scoul",   type=float, default=1.0, help="Strength of Coulomb interaction")
parser.add_argument("--shcorr",  type=float, default=1.0, help="Strength of H-bond interaction")
parser.add_argument("--sepairs", type=float, default=1.0, help="Strength of Epair interaction")
# setInput
parser.add_argument("--inputs",        type=str, default=None,                    help="List of input .xyz files", nargs='*')
parser.add_argument("--inputs_dir",    type=str, default='data',                  help="Directory where input files are located")
parser.add_argument("--dof_selection", type=str, default=None,                    help="DOF selection file")
parser.add_argument("--fetypes",       type=str, default='data/ElementTypes.dat', help="File with Element types")
parser.add_argument("--fatypes",       type=str, default='data/AtomTypes.dat',    help="File with Atom types")
# setPenalty
parser.add_argument("--clamp",           type=int,   default=1,      help="Hardly restrain the values of parameters during optimization")
parser.add_argument("--regularize",      type=int,   default=0,      help="Apply harmonic potentials to keep parameters within a specified range")
parser.add_argument("--regcountweight",  type=int,   default=0,      help="Apply further normalization on regularizing potentials")
parser.add_argument("--softclamp",       type=int,   default=0,      help="Apply soft clamping to specific samples")
parser.add_argument("--softclamp_start", type=float, default=0.0867, help="Minimum threshold in eV where soft clamping starts to kick in")
parser.add_argument("--softclamp_max",   type=float, default=0.1735, help="Maximum value in eV of the penalty function")
parser.add_argument("--user_weights",    type=int,   default=0,      help="Enable user weights during scan")
parser.add_argument("--weight_a",        type=float, default=1.0,    help="Weight amplitude 'a' for exp weight func")
parser.add_argument("--weight_alpha",    type=float, default=4.0,    help="Weight sharpness 'alpha' for exp weight func")
# setOptimization
parser.add_argument("--nstep",     type=int,   default=2000,  help="Fitting steps")
parser.add_argument("--ialg",      type=int,   default=2,     help="Optimization algorithm, 0=gradient descent, 1=damped dynamics, 2=gradient descent Barzilai-Borwein short step, 3=gradient descent Barzilai-Borwein long step")
parser.add_argument("--fmax",      type=float, default=1e-8,  help="Target force max for fitting")
parser.add_argument("--dt",        type=float, default=0.02,  help="Integrator dt")
parser.add_argument("--max_step",  type=float, default=0.05,  help="Max step")
parser.add_argument("--damping",   type=float, default=0.01,  help="Damping")
parser.add_argument("--iparallel", type=int,   default=0,     help="Use OpenMP for penalty evaluation or not (0=serial, 1=OpenMP)")
parser.add_argument("--bboltzpop", type=int,   default=1,     help="1=Use Boltzmann population as penalty function (0=use user-provided weights are used)")
# setOutput
parser.add_argument("--out_dir",            type=str, default=None,      help="Directory to save all output data (2D maps, 1D lines)")
parser.add_argument("--save_fmt",           type=str, default="gnuplot", help="Format for saved data", choices=["both","npz","gnuplot"])
parser.add_argument("--line",               type=int, default=1,         help="plot r_min(angle) and E_min(angle) lines")
parser.add_argument("--outxyz",             type=int, default=0,         help="Output XYZ with Epairs")
parser.add_argument("--savejustelementxyz", type=int, default=0,         help="Print only element names (not types) in output XYZ with Epairs")
parser.add_argument("--outxyz_fname",       type=str, default=None,      help="Filename for output XYZ with Epairs")
parser.add_argument("--kcal",               type=int, default=1,         help="Use kcal instead of eV in the output energies")
args = parser.parse_args()

# setVerbosity
fit.setVerbosity( verbosity=args.verbosity, idebug=args.idebug, PrintDOFs=args.printdofs, PrintfDOFs=args.printfdofs,
                  PrintBeforReg=args.printbeforreg, PrintAfterReg=args.printafterreg, PrintOverRepulsive=args.printoverrepulsive )

# setModel
fit.setModel( ivdW=args.ivdw, iCoul=args.icoul, iHbond=args.ihbond, Epairs=args.epairs, iEpairs=args.iepairs, kMorse=args.kmorse,
             Lepairs=args.lepairs, bPN=(args.bpn == 1), svdW=args.svdw, sCoul=args.scoul, sHcorr=args.shcorr, sEpairs=args.sepairs,
              SRcut=args.srcut, SR4n=args.sr4n, SR4m=args.sr4m )

# setInput
fit.loadTypes(fEtypes=args.fetypes, fAtypes=args.fatypes)
fit.loadDOFSelection(fname=args.dof_selection)
fname = os.path.join(args.inputs_dir, args.inputs[0])
fit.loadXYZ( fname, bAddEpairs=(args.epairs == 1), bOutXYZ=(args.outxyz == 1), bSaveJustElementXYZ=(args.savejustelementxyz == 1),
             OutXYZ_fname=args.outxyz_fname, bEvalOnlyCorrections=False, bAppend=False, bBoltzPop=(args.bboltzpop == 1) )
fit.getBuffs()

# setPenalty
fit.setPenalty( Clamp=args.clamp, Regularize=args.regularize, AddRegError=args.regularize, RegCountWeight=args.regcountweight )

# Run fitting
fit.run_PN( iparallel=args.iparallel, ialg=args.ialg, nstep=args.nstep, Fmax=args.fmax, dt=args.dt, damping=args.damping,
            max_step=args.max_step, bBoltzPop=(args.bboltzpop == 1) )

# Write error and model energies
Err, E_models, _ = fit.getEs(bDOFtoTypes=True, bEs=True)
penalty_file = os.path.join(args.out_dir, "penalty.dat")
with open(penalty_file, "w") as out:
    out.write(f"{Err:.20f}\n")
energy_file = os.path.join(args.out_dir, "model_energies.dat")
with open(energy_file, "w", encoding="utf-8") as out:
    for energy in E_models:
        out.write(f"{energy * 23.060547831:.20f}\n")    
# Write final DOF values
DOFnames = fit.loadDOFnames(args.dof_selection)
dof_file = os.path.join(args.out_dir, "final_dofs.dat")
with open(dof_file, "w") as out:
    with open(args.dof_selection) as selection:
        for name, value, line in zip(DOFnames, fit.DOFs, selection):
            if line.lstrip().startswith("#") or not line.split():
                continue
            out.write(f"{name} {value:.12g}\n")

print("Fitting finished successfully")
