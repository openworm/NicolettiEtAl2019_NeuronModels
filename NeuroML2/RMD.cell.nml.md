# Cell: RMD

Analysis of cell `RMD` in `RMD.cell.nml`

## Summary

```
*********** Summary (RMD) ************
* Notes: RMD cell from Nicoletti et al. 2019


*********** Morphology summary (RMD) ************
* Segments: 1
* SegmentGroups: 2

* SegmentGroup: soma_group; 1 members, 0 included groups, 1 segments
* SegmentGroup: all; 1 members, 0 included groups, 1 segments
*******************************************************


*********** Biophys summary (RMD) ************
* Membrane properties
	* SpikeThresh:
		* segment_groups: all
		* value: 0mV

	* SpecificCapacitance:
		* segment_groups: all
		* value: 0.09473225840707962 F_per_m2

	* InitMembPotential:
		* segment_groups: all
		* value: -69.445mV

	* ChannelDensity:
		* cond_density: 31.57741946902654 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: leak_chans
		* ion: non_specific
		* ion_channel: RMD_leak

		* cond_density: 3.9471774336283176 S_per_m2
		* erev: 30.0mV
		* segment_groups: all
		* id: nca_chans
		* ion: non_specific
		* ion_channel: RMD_nca

		* cond_density: 195.78000070796455 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: shal_chans
		* ion: k
		* ion_channel: RMD_shal

		* cond_density: 86.83790353982299 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: shak_chans
		* ion: k
		* ion_channel: RMD_shak

		* cond_density: 102.62661327433626 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: egl36_chans
		* ion: k
		* ion_channel: RMD_egl36

		* cond_density: 15.78870973451327 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: kir_chans
		* ion: k
		* ion_channel: RMD_kir

		* cond_density: 71.04919380530971 S_per_m2
		* erev: 60.0mV
		* segment_groups: all
		* id: unc2_chans
		* ion: ca
		* ion_channel: RMD_unc2

		* cond_density: 78.15411318584069 S_per_m2
		* erev: 60.0mV
		* segment_groups: all
		* id: egl19_chans
		* ion: ca
		* ion_channel: RMD_egl19

		* cond_density: 244.7250008849557 S_per_m2
		* erev: 60.0mV
		* segment_groups: all
		* id: cca_chans
		* ion: ca
		* ion_channel: RMD_cca

		* cond_density: 23.683064601769903 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: bk_chans
		* ion: k
		* ion_channel: RMD_bk

		* cond_density: 23.683064601769903 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: slo1_chans
		* ion: k
		* ion_channel: RMD_slo1

		* cond_density: 23.683064601769903 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: bk2_chans
		* ion: k
		* ion_channel: RMD_bk2

		* cond_density: 23.683064601769903 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: slo2_chans
		* ion: k
		* ion_channel: RMD_slo2

		* cond_density: 4.736612920353981 S_per_m2
		* erev: -80.0mV
		* segment_groups: all
		* id: sk_chans
		* ion: k
		* ion_channel: RMD_sk

* Intracellular properties
	* Species:
		* concentration_model: CaDynamics_RMD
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

![RMD.cell.nml_channeldens.svg](RMD_analysis_files/RMD.cell.nml_channeldens.svg)

<details>
<summary>More info</summary>

| Id | Ion channel | Ion | Type | Conductance density | Reversal potential | Segment group |
|---|---|---|---|---|---|---|
| leak_chans | RMD_leak | non_specific | ChannelDensity | 31.57741946902654 S_per_m2 | -80.0mV | all |
| nca_chans | RMD_nca | non_specific | ChannelDensity | 3.9471774336283176 S_per_m2 | 30.0mV | all |
| shal_chans | RMD_shal | k | ChannelDensity | 195.78000070796455 S_per_m2 | -80.0mV | all |
| shak_chans | RMD_shak | k | ChannelDensity | 86.83790353982299 S_per_m2 | -80.0mV | all |
| egl36_chans | RMD_egl36 | k | ChannelDensity | 102.62661327433626 S_per_m2 | -80.0mV | all |
| kir_chans | RMD_kir | k | ChannelDensity | 15.78870973451327 S_per_m2 | -80.0mV | all |
| unc2_chans | RMD_unc2 | ca | ChannelDensity | 71.04919380530971 S_per_m2 | 60.0mV | all |
| egl19_chans | RMD_egl19 | ca | ChannelDensity | 78.15411318584069 S_per_m2 | 60.0mV | all |
| cca_chans | RMD_cca | ca | ChannelDensity | 244.7250008849557 S_per_m2 | 60.0mV | all |
| bk_chans | RMD_bk | k | ChannelDensity | 23.683064601769903 S_per_m2 | -80.0mV | all |
| slo1_chans | RMD_slo1 | k | ChannelDensity | 23.683064601769903 S_per_m2 | -80.0mV | all |
| bk2_chans | RMD_bk2 | k | ChannelDensity | 23.683064601769903 S_per_m2 | -80.0mV | all |
| slo2_chans | RMD_slo2 | k | ChannelDensity | 23.683064601769903 S_per_m2 | -80.0mV | all |
| sk_chans | RMD_sk | k | ChannelDensity | 4.736612920353981 S_per_m2 | -80.0mV | all |

### Conductance density ranges

| Ion channel | Min | Max |
|---|---|---|
| RMD_shal | 195.78 S/m² | 195.78 S/m² |
| RMD_egl36 | 102.6266 S/m² | 102.6266 S/m² |
| RMD_shak | 86.8379 S/m² | 86.8379 S/m² |
| RMD_bk | 23.6831 S/m² | 23.6831 S/m² |
| RMD_bk2 | 23.6831 S/m² | 23.6831 S/m² |
| RMD_slo1 | 23.6831 S/m² | 23.6831 S/m² |
| RMD_slo2 | 23.6831 S/m² | 23.6831 S/m² |
| RMD_kir | 15.7887 S/m² | 15.7887 S/m² |
| RMD_sk | 4.7366 S/m² | 4.7366 S/m² |
| RMD_cca | 244.725 S/m² | 244.725 S/m² |
| RMD_egl19 | 78.1541 S/m² | 78.1541 S/m² |
| RMD_unc2 | 71.0492 S/m² | 71.0492 S/m² |
| RMD_leak | 31.5774 S/m² | 31.5774 S/m² |
| RMD_nca | 3.9472 S/m² | 3.9472 S/m² |

### Reversal potentials and capacitances

| Property | Value |
|---|---|
| E K | -80 mV |
| E Ca | 60 mV |
| E pas | 30 mV |
| C (all) | 9.4732 µF/cm² |

</details>

## Channel info

Ion channel kinetics at T = 6.3 degC, [Ca2+] = 5e-05 mM. IV curves use the reversal potential of the channel on this cell (0 mV if none is set, e.g. for Nernst channel densities).

### RMD_shal

**Ion:** k  
**Defined in:** `RMD_shal.channel.nml`  
**Conductance:** g = gmax * m<sup>3</sup> * h   
**Notes:** RMD_shal channel from Nicoletti et al. 2019

![RMD_shal.png](RMD_analysis_files/RMD_shal.png)

### RMD_shak

**Ion:** k  
**Defined in:** `RMD_shak.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_shak channel from Nicoletti et al. 2019

![RMD_shak.png](RMD_analysis_files/RMD_shak.png)

### RMD_egl36

**Ion:** k  
**Defined in:** `RMD_egl36.channel.nml`  
**Conductance:** g = gmax * m   
**Notes:** RMD_egl36 channel from Nicoletti et al. 2019

![RMD_egl36.png](RMD_analysis_files/RMD_egl36.png)

### RMD_kir

**Ion:** k  
**Defined in:** `RMD_kir.channel.nml`  
**Conductance:** g = gmax * m   
**Notes:** RMD_kir channel from Nicoletti et al. 2019

![RMD_kir.png](RMD_analysis_files/RMD_kir.png)

### RMD_bk

**Ion:** k  
**Defined in:** `RMD_bk.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_bk channel from Nicoletti et al. 2019

![RMD_bk.png](RMD_analysis_files/RMD_bk.png)

### RMD_slo1

**Ion:** k  
**Defined in:** `RMD_slo1.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_slo1 channel from Nicoletti et al. 2019

![RMD_slo1.png](RMD_analysis_files/RMD_slo1.png)

### RMD_bk2

**Ion:** k  
**Defined in:** `RMD_bk2.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_bk2 channel from Nicoletti et al. 2019

![RMD_bk2.png](RMD_analysis_files/RMD_bk2.png)

### RMD_slo2

**Ion:** k  
**Defined in:** `RMD_slo2.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_slo2 channel from Nicoletti et al. 2019

![RMD_slo2.png](RMD_analysis_files/RMD_slo2.png)

### RMD_sk

**Ion:** k  
**Defined in:** `RMD_sk.channel.nml`  
**Conductance:** g = gmax * m   
**Notes:** RMD_sk channel from Nicoletti et al. 2019

![RMD_sk.png](RMD_analysis_files/RMD_sk.png)

### RMD_unc2

**Ion:** ca  
**Defined in:** `RMD_unc2.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_unc2 channel from Nicoletti et al. 2019

![RMD_unc2.png](RMD_analysis_files/RMD_unc2.png)

### RMD_egl19

**Ion:** ca  
**Defined in:** `RMD_egl19.channel.nml`  
**Conductance:** g = gmax * m * h   
**Notes:** RMD_egl19 channel from Nicoletti et al. 2019

![RMD_egl19.png](RMD_analysis_files/RMD_egl19.png)

### RMD_cca

**Ion:** ca  
**Defined in:** `RMD_cca.channel.nml`  
**Conductance:** g = gmax * m<sup>2</sup> * h   
**Notes:** RMD_cca channel from Nicoletti et al. 2019

![RMD_cca.png](RMD_analysis_files/RMD_cca.png)

### RMD_leak

**Ion:** non_specific  
**Defined in:** `RMD_leak.channel.nml`  
**Conductance:** g = gmax   
**Notes:** RMD_leak channel from Nicoletti et al. 2019

Passive channel (no gates): no kinetics to plot.

### RMD_nca

**Ion:** non_specific  
**Defined in:** `RMD_nca.channel.nml`  
**Conductance:** g = gmax   
**Notes:** RMD_nca channel from Nicoletti et al. 2019

Passive channel (no gates): no kinetics to plot.
