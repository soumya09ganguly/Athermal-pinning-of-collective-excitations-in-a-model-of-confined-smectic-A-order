#!/usr/bin/env python3
"""Render the saved independent center-representation control; no FK rerun.

python render_center_interpolation_control.py --data candidate_interpolation_control.json --out .
"""
import argparse,json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 d=json.loads(a.data.read_text());n,j=512,27;old=np.array(d['original_centers']);new=np.array(d['control_centers']);order=np.arange(j);uniform=order*n/j
 olderr=old-uniform;olderr-=olderr.mean();newerr=new-uniform;newerr-=newerr.mean()
 plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'legend.fontsize':9,'pdf.fonttype':42,'svg.fonttype':'none'})
 fig,axs=plt.subplots(1,3,figsize=(13.4,4.45),layout='constrained');c1='#d45f19';c2='#006b8f'
 ax=axs[0];ax.plot(order+1,olderr*1e6,'o-',color=c1,label='Piecewise linear roots',ms=3);ax.plot(order+1,newerr*1e6,'s--',color=c2,label='Fourier roots',ms=3)
 ax.set(xlabel='Soliton center number',ylabel='Deviation from uniform train (10⁻⁶ sites)',title='(a) Center locations depend on interpolation');ax.axhline(0,color='0.65',lw=.7);ax.legend(loc='upper left',framealpha=.9);ax.grid(alpha=.2)
 ax=axs[1];orders=np.arange(1,7);lags=orders*n/j
 ax.plot(lags,d['original_sigma16']['recurrences'],'o-',color=c1,label='Piecewise linear centers');ax.plot(lags,d['control_sigma16']['recurrences'],'s--',color=c2,label='Fourier centers')
 ax.set(xlabel='Separation r (particle-index sites)',ylabel='C(r) / C(0) at recurrence positions',title='(b) Apparent recurrence decay disappears',ylim=(.79,1.025));ax.legend(loc='lower left',framealpha=.9);ax.grid(alpha=.2)
 ax=axs[2];labels=['Main harmonic ±27','Long wavelength ±1'];x=np.arange(2);w=.35
 oldv=[d['original_sigma16']['dominant_27_pair'],d['original_sigma16']['low_1_pair']];newv=[d['control_sigma16']['dominant_27_pair'],d['control_sigma16']['low_1_pair']]
 ax.bar(x-w/2,oldv,w,color=c1,label='Piecewise linear centers');ax.bar(x+w/2,newv,w,color=c2,label='Fourier centers');ax.set(xticks=x,xticklabels=labels,ylabel='Fraction of centered-density variance',title='(c) Smoothing exposes low-frequency beating',ylim=(0,1.12));ax.tick_params(axis='x',labelsize=9);ax.grid(axis='y',alpha=.2)
 for k,(ov,nv) in enumerate(zip(oldv,newv)):
  ax.text(k-w/2,ov+.025,f'{ov:.3f}',ha='center',fontsize=9);ax.text(k+w/2,nv+.025,f'{nv:.1e}' if nv<1e-4 else f'{nv:.3f}',ha='center',fontsize=9)
 fig.suptitle('Supplemental representation control: N = 512, j = 27, g = 10⁻⁴, Gaussian width σ = 16 sites',fontsize=12)
 for ext in ['png','pdf','svg']:fig.savefig(a.out/('SUPPLEMENT_CENTER_INTERPOLATION_CONTROL.'+ext),dpi=200 if ext=='png' else None)
 plt.close(fig)
 print('Rendered supplemental PNG, PDF and SVG.')
if __name__=='__main__':main()
