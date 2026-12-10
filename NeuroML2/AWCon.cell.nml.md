# Cell: AWCon

Analysis of cell `AWCon` in `AWCon.cell.nml`

## Summary

```
*********** Summary (AWCon) ************
* Notes: AWCon cell from Nicoletti et al. 2019


*********** Morphology summary (AWCon) ************
* Segments: 1
* SegmentGroups: 2

* SegmentGroup: soma_group; 1 members, 0 included groups, 1 segments
* SegmentGroup: all; 1 members, 0 included groups, 1 segments
*******************************************************


*********** Biophys summary (AWCon) ************
* Membrane properties
	* SpikeThresh:
		* segment_groups: all
		* value: 0mV

	* SpecificCapacitance:
		* value: 0.04437407750320924 F_per_m2
		* segment_groups: all

	* InitMembPotential:
		* value: -69.445mV
		* segment_groups: all

	* ChannelDensity:
		* ion_channel: AWCon_leak
		* cond_density: 3.8648390083440307 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: leak_chans
		* ion: non_specific

		* ion_channel: AWCon_nca
		* cond_density: 0.7872820202182285 S_per_m2
		* erev: 30.0mV
		* segment_groups: all
		* id: nca_chans
		* ion: non_specific

		* ion_channel: AWCon_shal
		* cond_density: 41.51123379332477 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: shal_chans
		* ion: k

		* ion_channel: AWCon_kvs1
		* cond_density: 11.45137483953787 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: kvs1_chans
		* ion: k

		* ion_channel: AWCon_shak
		* cond_density: 1.4314218549422337 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: shak_chans
		* ion: k

		* ion_channel: AWCon_kqt3
		* cond_density: 7.872820202182285 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: kqt3_chans
		* ion: k

		* ion_channel: AWCon_egl2
		* cond_density: 12.167085767008984 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: egl2_chans
		* ion: k

		* ion_channel: AWCon_kir
		* cond_density: 9.304242057124519 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: kir_chans
		* ion: k

		* ion_channel: AWCon_unc2
		* cond_density: 14.314218549422336 S_per_m2
		* erev: 60.0mV
		* segment_groups: all
		* id: unc2_chans
		* ion: ca

		* ion_channel: AWCon_egl19
		* cond_density: 22.18703875160462 S_per_m2
		* erev: 60.0mV
		* segment_groups: all
		* id: egl19_chans
		* ion: ca

		* ion_channel: AWCon_cca
		* cond_density: 10.019952984595633 S_per_m2
		* erev: 60.0mV
		* segment_groups: all
		* id: cca_chans
		* ion: ca

		* ion_channel: AWCon_bk
		* cond_density: 1.574564040436457 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: bk_chans
		* ion: k

		* ion_channel: AWCon_slo1
		* cond_density: 1.574564040436457 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: slo1_chans
		* ion: k

		* ion_channel: AWCon_bk2
		* cond_density: 1.4314218549422337 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: bk2_chans
		* ion: k

		* ion_channel: AWCon_slo2
		* cond_density: 1.4314218549422337 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: slo2_chans
		* ion: k

		* ion_channel: AWCon_sk
		* cond_density: 0.8588531129653401 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: sk_chans
		* ion: k

* Intracellular properties
	* Species:
		* concentration_model: CaDynamics_AWCon
		* ion: ca
		* id: ca
		* initial_concentration: 5e-5 mM
		* initial_ext_concentration: 2 mM
		* segment_groups: all

	* Resistivity:
		* value: 0.1 kohm_cm
		* segment_groups: all

*******************************************************
```

## Channel densities

![AWCon.cell.nml_channeldens.svg](AWCon_analysis_files/AWCon.cell.nml_channeldens.svg)

<details>
<summary>More info</summary>

| Id | Ion channel | Ion | Type | Conductance density | Reversal potential | Segment group |
|---|---|---|---|---|---|---|
| leak_chans | AWCon_leak | non_specific | ChannelDensity | 3.8648390083440307 S_per_m2 | -80.0mV | all |
| nca_chans | AWCon_nca | non_specific | ChannelDensity | 0.7872820202182285 S_per_m2 | 30.0mV | all |
| shal_chans | AWCon_shal | k | ChannelDensity | 41.51123379332477 S_per_m2 | -80.0mV | all |
| kvs1_chans | AWCon_kvs1 | k | ChannelDensity | 11.45137483953787 S_per_m2 | -80.0mV | all |
| shak_chans | AWCon_shak | k | ChannelDensity | 1.4314218549422337 S_per_m2 | -80.0mV | all |
| kqt3_chans | AWCon_kqt3 | k | ChannelDensity | 7.872820202182285 S_per_m2 | -80.0mV | all |
| egl2_chans | AWCon_egl2 | k | ChannelDensity | 12.167085767008984 S_per_m2 | -80.0mV | all |
| kir_chans | AWCon_kir | k | ChannelDensity | 9.304242057124519 S_per_m2 | -80.0mV | all |
| unc2_chans | AWCon_unc2 | ca | ChannelDensity | 14.314218549422336 S_per_m2 | 60.0mV | all |
| egl19_chans | AWCon_egl19 | ca | ChannelDensity | 22.18703875160462 S_per_m2 | 60.0mV | all |
| cca_chans | AWCon_cca | ca | ChannelDensity | 10.019952984595633 S_per_m2 | 60.0mV | all |
| bk_chans | AWCon_bk | k | ChannelDensity | 1.574564040436457 S_per_m2 | -80.0mV | all |
| slo1_chans | AWCon_slo1 | k | ChannelDensity | 1.574564040436457 S_per_m2 | -80.0mV | all |
| bk2_chans | AWCon_bk2 | k | ChannelDensity | 1.4314218549422337 S_per_m2 | -80.0mV | all |
| slo2_chans | AWCon_slo2 | k | ChannelDensity | 1.4314218549422337 S_per_m2 | -80.0mV | all |
| sk_chans | AWCon_sk | k | ChannelDensity | 0.8588531129653401 S_per_m2 | -80.0mV | all |

### Conductance density ranges

| Ion channel | Min | Max |
|---|---|---|
| AWCon_shal | 41.5112 S/m² | 41.5112 S/m² |
| AWCon_egl2 | 12.1671 S/m² | 12.1671 S/m² |
| AWCon_kvs1 | 11.4514 S/m² | 11.4514 S/m² |
| AWCon_kir | 9.3042 S/m² | 9.3042 S/m² |
| AWCon_kqt3 | 7.8728 S/m² | 7.8728 S/m² |
| AWCon_bk | 1.5746 S/m² | 1.5746 S/m² |
| AWCon_slo1 | 1.5746 S/m² | 1.5746 S/m² |
| AWCon_bk2 | 1.4314 S/m² | 1.4314 S/m² |
| AWCon_shak | 1.4314 S/m² | 1.4314 S/m² |
| AWCon_slo2 | 1.4314 S/m² | 1.4314 S/m² |
| AWCon_sk | 0.8589 S/m² | 0.8589 S/m² |
| AWCon_egl19 | 22.187 S/m² | 22.187 S/m² |
| AWCon_unc2 | 14.3142 S/m² | 14.3142 S/m² |
| AWCon_cca | 10.02 S/m² | 10.02 S/m² |
| AWCon_leak | 3.8648 S/m² | 3.8648 S/m² |
| AWCon_nca | 0.7873 S/m² | 0.7873 S/m² |

### Reversal potentials and capacitances

| Property | Value |
|---|---|
| E K | -80 mV |
| E Ca | 60 mV |
| E pas | 30 mV |
| C (all) | 4.4374 µF/cm² |

</details>

## Channel info

Ion channel kinetics at T = 6.3 degC, [Ca2+] = 5e-05 mM. IV curves use the reversal potential of the channel on this cell (0 mV if none is set, e.g. for Nernst channel densities).

### AWCon_shal

**Ion:** k  
**Defined in:** `AWCon_shal.channel.nml`  
**Conductance:** g = gmax * m<sup>3</sup> * h   
**Notes:** AWCon_shal channel from Nicoletti et al. 2019

![AWCon_shal.png](AWCon_analysis_files/AWCon_shal.png)

### AWCon_kvs1

**Ion:** k  
**Defined in:** `AWCon_kvs1.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_kvs1 channel from Nicoletti et al. 2019

![AWCon_kvs1.png](AWCon_analysis_files/AWCon_kvs1.png)

### AWCon_shak

**Ion:** k  
**Defined in:** `AWCon_shak.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_shak channel from Nicoletti et al. 2019

![AWCon_shak.png](AWCon_analysis_files/AWCon_shak.png)

### AWCon_kqt3

**Ion:** k  
**Defined in:** `AWCon_kqt3.channel.nml`  
**Conductance:** g = gmax * m * w * s   
**Notes:** AWCon_kqt3 channel from Nicoletti et al. 2019

![AWCon_kqt3.png](AWCon_analysis_files/AWCon_kqt3.png)

### AWCon_egl2

**Ion:** k  
**Defined in:** `AWCon_egl2.channel.nml`  
**Conductance:** g = gmax * m   
**Notes:** AWCon_egl2 channel from Nicoletti et al. 2019

![AWCon_egl2.png](AWCon_analysis_files/AWCon_egl2.png)

### AWCon_kir

**Ion:** k  
**Defined in:** `AWCon_kir.channel.nml`  
**Conductance:** g = gmax * m   
**Notes:** AWCon_kir channel from Nicoletti et al. 2019

![AWCon_kir.png](AWCon_analysis_files/AWCon_kir.png)

### AWCon_bk

**Ion:** k  
**Defined in:** `AWCon_bk.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_bk channel from Nicoletti et al. 2019

![AWCon_bk.png](AWCon_analysis_files/AWCon_bk.png)

### AWCon_slo1

**Ion:** k  
**Defined in:** `AWCon_slo1.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_slo1 channel from Nicoletti et al. 2019

![AWCon_slo1.png](AWCon_analysis_files/AWCon_slo1.png)

### AWCon_bk2

**Ion:** k  
**Defined in:** `AWCon_bk2.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_bk2 channel from Nicoletti et al. 2019

![AWCon_bk2.png](AWCon_analysis_files/AWCon_bk2.png)

### AWCon_slo2

**Ion:** k  
**Defined in:** `AWCon_slo2.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_slo2 channel from Nicoletti et al. 2019

![AWCon_slo2.png](AWCon_analysis_files/AWCon_slo2.png)

### AWCon_sk

**Ion:** k  
**Defined in:** `AWCon_sk.channel.nml`  
**Conductance:** g = gmax * m   
**Notes:** AWCon_sk channel from Nicoletti et al. 2019

![AWCon_sk.png](AWCon_analysis_files/AWCon_sk.png)

### AWCon_unc2

**Ion:** ca  
**Defined in:** `AWCon_unc2.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_unc2 channel from Nicoletti et al. 2019

![AWCon_unc2.png](AWCon_analysis_files/AWCon_unc2.png)

### AWCon_egl19

**Ion:** ca  
**Defined in:** `AWCon_egl19.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** AWCon_egl19 channel from Nicoletti et al. 2019

![AWCon_egl19.png](AWCon_analysis_files/AWCon_egl19.png)

### AWCon_cca

**Ion:** ca  
**Defined in:** `AWCon_cca.channel.nml`  
**Conductance:** g = gmax * m<sup>2</sup> * h   
**Notes:** AWCon_cca channel from Nicoletti et al. 2019

![AWCon_cca.png](AWCon_analysis_files/AWCon_cca.png)

### AWCon_leak

**Ion:** non_specific  
**Defined in:** `AWCon_leak.channel.nml`  
**Conductance:** g = gmax   
**Notes:** AWCon_leak channel from Nicoletti et al. 2019

Passive channel (no gates): no kinetics to plot.

### AWCon_nca

**Ion:** non_specific  
**Defined in:** `AWCon_nca.channel.nml`  
**Conductance:** g = gmax   
**Notes:** AWCon_nca channel from Nicoletti et al. 2019

Passive channel (no gates): no kinetics to plot.
