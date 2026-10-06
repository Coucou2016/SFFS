This manuscript is a preprint and will be shortly submitted for publication to a scientific journal. As a function of the peer-reviewing process that this manuscript will undergo, its structure and content may change.

If accepted, the final version of this manuscript will be available via the 'Peer-reviewed Publication DOI' link on the right-hand side of this webpage. Please feel free to contact any of the authors; we welcome feedback.

# A breakthrough in fast flood simulation 

B. van den Bout ${ }^{1 *}$, V. G. Jetten ${ }^{1}$, C. J. van Westen ${ }^{1}$, L. Lombardo ${ }^{1}$<br>${ }^{1}$ University of Twente, Faculty of Geo-Information Science and Earth Observation<br>*b.vandenbout@utwente.nl<br>Twente University,<br>Hengelosestraat 99, 7514AE, Enschede, The Netherlands<br>Highlights<br>- A new innovative fast approximate flood simulation method<br>- Employment of fast sweeping numerical algorithms to quickly estimate flow networks<br>- Over 1500 times faster in the shown cases of flash and fluvial floods, with similar accuracy to full simulation


#### Abstract

The current status of technological advancement does not allow to generate complete flood simulations in real-time for large geographic areas. This hinders warning-systems, interactive planning tools and detailed forecasts and as a consequence the population cannot be quickly or reliably informed of where large masses of water will flow. Our novel method computes flood hazard maps over three orders of magnitude faster than current state-of-the-art methods. It applies physically-based principles of steady-state flow to evade full dynamic aspects of flood simulations. It directly estimates the relevant information for flood hazard, such as peak flow height, velocity and flood arrival time. Performance indicators show similar or exceeding accuracy compared to traditional flow models depending on the type of event and quality of the used elevation data. In our tests, computational costs are reduced on average by a factor 1500. As a result, the developed method provides new perspective for the field of flood hazards, flood risk reduction through new types of early-warning systems, and user-interactive hazard assessment systems. As climate change is expected to aggravate flood hazard, the presented method can bring necessary efficiency to flood simulation and thereby save lives and livelihoods.


Keywords: Floods, Flow networks, Algorithms, Forecasting.

## 1. Introduction

Floods are the most frequently occurring type of disasters, and 44\% percent of all disasters occurring in the past decades consists of coastal, alluvial, flash floods and pluvial floods (UNDRR, 2020). The immense world-wide economic and social impacts of flooding urge for more efforts in flood risk reduction, where fast and accurate flood hazard assessment tools play a crucial role (Stelling \& Verwey, 2006). Physically-based numerical simulation tools have been applied to Disaster Risk Reduction (DRR) and Early Warning Systems (EWS) in both national scale and local scale. Such models generally employ an adaptation of the Saint-Venant equations for shallow water flow, combined with force descriptions related to gravity, pressure and friction (Delestre et al., 2014). When parameterized with elevation, surface and sub-surface related data, a full dynamic simulation is carried out. These models provide relevant information such as maximum flow height, maximum flow velocity and flood arrival time (Sanders, 2017).

The applicability of physically-based flood modelling has suffered from its computational demands. Efficient, simplified methods (e.g. non-spatial: curve-number method or the rational method) remained popular in engineering applications (Rahman, Haddad, Zaman, Kuczera, \& Weinmann, 2011). These tools predict only peak discharge, and are much less dependent on data quality and spatial details. Heuristic approaches exist in the form of fast approximate cellular automata (Gibson
et al., 2016; Jamali, Bach, Cunningham, \& Deletic, 2019) and machine learning models (Mosavi, Ozturk, \& Chau, 2018). These computational systems lose their physical basis but can be designed to quickly replicate the flowing behavior of water. Full spatial dynamical simulations have also seen improvements to efficiency. Techniques such as quad-tree domain subdivision, supercell water redistribution and parallelization on CPU and GPU compute power have been adopted for a significant reduction in computation times (Kalyanapu, Shankar, Pardyjak, Judi, \& Burian, 2011; Liang, Du, Hall, \& Borthwick, 2008; Yu \& Lane, 2006). However, despite the benefits of all these techniques, current method remain either too inaccurate for flood hazard assessment, or too computationally demanding for real-time application.

In this article, we present a new method for computation of flood hazard maps that decreases simulation time by a factor 1514 on our five study sites. Our method (SFFS; Super-Fast Flood Simulation) is based on the Steady-State assumption, which entails the incoming and outgoing discharge (q) in each area are equal, resulting in zero net height change over time. Steady state conditions are not commonly met in nature, as rainfall and infiltration are dynamic processes. However, we apply an innovative approach to employ steady state simulation in order to speed up regular flood hazard simulation. In section two, we describe the method and related algorithms. In section three, we compare the method with full simulation, observations and other fast approximate methods for various type of flood events. In section 4 we discuss the potential usage, strengths and benefits of the new method.

## 2. Materials and methods

The method uses a combination of four innovative concepts, which are further expanded in the methods section.

- Fast steady-state flow accumulation solver
- Inversion of flow accumulation field
- Compensation for partial steady-state (when applicable)
- Adaptive solver to refine pressure-driven inundation

The data requirements for the method are limited compared to more advanced flood simulation models. Our models requires data on the event duration, and rainfall intensity (can be spatial), Mannings Surface roughness (can be spatial) and elevation of the terrain. These datasets can be obtained from global datasets of rainfall (e.g. GPM), elevation (e.g. SRTM), and land cover (e.g. Corine, GlobCover), which gives the opportunity to use the model in data scarce regions. More detailed datasets (e.g. LiDAR-based elevation data) and field measurements and verification, however, are critical in obtaining high quality data. Note that, because of the steady-state assumption, the model is not fully dynamic. The presented method attempts to circumvent the need for full dynamic simulation, instead directly estimating several variables that are of high importance. Outputs include peak flow height, peak flow velocity, peak discharge and flood arrival time.

### 2.1 Steady State Flow Accumulation

The steady-state solver is based on flow theory, which is closely linked to the Saint-Venant equations and considers flow states with time-constant input, and a resulting non-dynamic flow states (de Saint-Venant, 1871). In such cases, a constant velocity field is present, and mass conservation results in inflow equal to outflow ( $Q_{\text {in }}=Q_{\text {out }}$, where $Q$ is water discharge). A special property of these flow states is that accumulation of water sources through the network is equal to the steady-state discharge, as the accumulation of all upstream incoming flows must equal local outflow.

We developed an extremely efficient algorithm for steady-state flow using multi-directional sweeping, based on the fast sweeping method (Zhao, 2005). Traditional methods loop over elements of the domain and transfer fluxes to direct neighbors. Our implementation sweeps the data through the velocity-field in-place, allowing for material to travel large stretched of space in a single iterations. In particular, as long as the principle directions are the same, the material flux can be accumulated through the network within a single iteration. For more general application, material moves along similar directions in a single iteration (Figure 1).
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-04.jpg?height=523&width=1532&top_left_y=641&top_left_x=252)

Figure 11 Left) Traditional flow accumulation algorithm. Right) Our implementation using multi-directional sweeping.
As a result, typical flow accumulation over terrain is solved an order of magnitude faster. In the example of figure 2, only requiring 21 iterations as opposed to 820, while the terrain is far from a smooth ideal case.
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-04.jpg?height=983&width=1397&top_left_y=1487&top_left_x=238)

Figure 2 The accumulation of flow after several iterations of our multi-directional sweeping algorithm. Area is the Grand-Bay catchment on Dominica.

We use this algorithm first to create a monotonically-increasing elevation model (hydrologicallycorrected). Using the same multi-directional sweep algorithm, we can accumulate direction-specific slope to reconstruct the elevation model. By limiting the slope in $x$ - and $y$ direction to be strictly positive, we can efficiently reconstruct the elevation model without depressions.

Using the $x$ - and $y$-direction gradient of the corrected elevation model as velocity field, we can now accumulate precipitation through the network to get flow accumulation (which equals steady-state flow). Our usage of terrain slope as a directional flow network means that, for now, we ignore pressure forces bot only consider gravitational and frictional forces for the direction of movement. This will be compensated in a later stage.

### 2.2 Inversed flow accumulation

As a result of the steady-state simulation described above, we have obtained the steady-state discharge in space. Natural systems however, encounter dynamic precipitation, and are often too large to be covered by an approximate steady-state flow. Instead, a discharge wave will propagate through the flow network. We can define the flow accumulation as (Equation 1).
$A F(R)=Q_{a f}$
Where $\mathrm{AF}(x)$ is the flow accumulation algorithm, which takes a source material as input, and returns the accumulated throughput of that source material when it follows the velocity-field.

To invert the flow accumulation values and obtain flow heights, we employ Mannings surface flow law, which is an inversion of the momentum balance of kinematic flow. Thus, our flow height becomes (Equation 2).
$h_{a f}=\left(\frac{a_{a f}}{d x} \frac{n}{\sqrt{s}}\right)^{\frac{3}{5}}$
The methods described above are the principal components responsible for the speed of the presented method. The fast estimation of steady-state velocity-fields linked with inverted flow accumulation-fields provides an extremely fast method for estimation of steady-state flow heights. Spatial precipitation can be used as input, as the flow accumulation algorithm will then estimate the steady-state flow accordingly.

### 2.3 Compensation for partial steady state

In order to compensate for the partial steady-state, we carry out a compensation scheme based on spatial properties of flow networks. When observing the shapes of catchments, it has been often noted that there is a power-type relationship between the distance to an outlet and the contributing area at that distance (e.g. a circle with an outlet at its center has more area further away from the outlet, growing quadratically with distance) (Equation 3).
$\operatorname{PDF}(s)=\frac{(1-b)}{s_{\max }}\left(\frac{s}{s_{\max }}\right)^{b}$
Where PDF is the probability density (normalized), $s$ is the distance (meters), $s_{\text {max }}$ is the maximum distance (meters) and $b$ is the catchment shape parameter (-).
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-06.jpg?height=547&width=1565&top_left_y=289&top_left_x=254)

Figure 2 There is a direct proportionality between the discharge progression in the flow accumulation scheme and the frequency of pixels with a relative time to arrival for the observation point.

From our flow accumulation algorithm, we can define two conditions which let us determine the values of the catchment shape parameter, and the catchment maximum distance. The first condition is the average distance from the gridcells in the catchment to the outlet, which can be obtained through integration of the PDF, or through the flow accumulation method (Equation 4).
$\langle s\rangle=\frac{\int_{0}^{s} \max s \frac{(1-\mathrm{b})}{s_{\text {max }}}\left(\frac{\mathrm{s}}{s_{\text {max }}}\right)^{b} d s}{\int_{0}^{s} \max \left(\frac{1-\mathrm{b})}{s_{\text {max }}}\left(\frac{\mathrm{s}}{s_{\text {max }}}\right)^{b} d s\right.}=\frac{(1+b) s_{\text {max }}}{2+b}, \quad\langle s\rangle=\frac{\Delta x A F(A F(1))}{A F(1)}$
The second condition comes from the fact that our methods assume there is a single outlet gridell, which has specified area. This is the only area that lies between a distance of 0 and $\Delta x$. To obtain gridcell density, we scale the PDF with the total number of gridcells $(A F(1))$ and integrate from a distance of 0 to $\Delta x$ (Equation 5).
$1=\int_{0}^{\Delta x} A F(1) \frac{(1-\mathrm{b})}{\mathrm{s}_{\max }}\left(\frac{\mathrm{s}}{\mathrm{s}_{\max }}\right)^{b} d s=A F(1)\left(\frac{\Delta x}{L}\right)^{1+b}$
The peak flow of each location depends on the partial steady state of all contributing locations. Thus, we need to know the relative frequencies of probability density function (PDF) of the upstream pixels with respect to normalized simulation time. Some properties of the flow accumulation scheme can be leveraged for this purpose (Figure 6).

Consider now the discharge progressing through the catchment at distance s. Each infinitesimal interval of s represents a set of points within the catchment that are an equal distance removed from the point under consideration. We can express the total discharge currently passing through that set of points as equation 6. The total discharge in an infinitesimal interval $\left(Q_{t}\right)$ is equal to the average unit discharge at that interval $\left(Q_{u n i t, t}\right)$ multiplied by the flow width $(\propto \operatorname{PDF}(t))$. This assumes a linear kinematic-wave system.
$Q_{t}(t)=P D F(t) Q_{\text {unit }, t}(t)=\frac{P D F(t) Q_{\text {total }}}{P D F(t)}=Q_{\text {total }}$
Where $\mathrm{Q}_{t}$ is the cumulative discharge in an interval of relative time and $\mathrm{Q}_{\mathrm{unit}, \mathrm{t}}$ is the discharge per unit flow width along a relative-time interval of the catchment.

In a rainfall-fed context, areas upstream are fed by a smaller area, so their discharge should be lowered based on the relative size of the area attributing to flow at that point. This assumes precipitation is distributed homogeneously through a catchment.
$\frac{Q_{t}(s)}{Q_{\text {total }}}=\frac{1-C D F\left(s_{\max }-s\right)}{C D F\left(s_{\max }\right)} \frac{Q_{\text {total }}}{Q_{\text {total }}}=\frac{1-C D F\left(s_{\max }-s\right)}{1}=1-\left(1-\frac{s}{s_{\max }}\right)^{1+b}$
Now, we can employ the fact that because of the partial steady-state, each pixel is not fed by its entire catchment, but instead by an area $1-\operatorname{CDF}(s)-\left(1-\operatorname{CDF}\left(1-\left(s-s_{\text {steady }}\right)\right)\right)$. Thus, the non-steady state discharge becomes
$\frac{\mathrm{Q}_{t}(s)}{\mathrm{Q}_{\text {total }}}=1-\operatorname{CDF}\left(\mathrm{s}_{\text {max }}-\mathrm{s}\right)-\left(1-\operatorname{CDF}\left(\mathrm{s}_{\text {max }}-\mathrm{s}_{\text {steady }}\right)\right) \quad t>t_{\text {event }}$
$\frac{\mathrm{Q}_{\mathrm{t}}(s)}{\mathrm{Q}_{\text {total }}}=1-C D F\left(\mathrm{~s}_{\text {max }}-\mathrm{s}\right) \quad t \leq t_{\text {event }}$
The maximum discharge slice now becomes a matter of taking the peak of this relationship to compensate the steady-state discharge, which finally becomes
$f_{s s}=1-\left(1-\frac{\mathrm{s}}{\mathrm{s}_{\text {max }}}\right)^{1+b}-\left(1-\left(1-\frac{\mathrm{s}_{\text {steady }}}{\mathrm{s}_{\text {max }}}\right)^{1+b}\right.$
$\mathrm{s}_{\text {max }}>s_{\text {steady }}$
10
$f_{s s}=1$
$\mathrm{s}_{\text {max }} \leq s_{\text {steady }}$
11
Where $f_{s s}$ is the correction factor that compensates for the partial steady-state flow. Finally, our corrected peak discharge becomes
$q=A F\left(R(\Delta x)^{2}\right)$
12

### 2.4 Adaptive Solver to refine pressure-driven inundation

Our final step uses a diffusive wave solver that includes gravity, friction, pressure and advection, but ignored inertial terms. Utilizing a Darcy-Weisbach friction law and linearized gravity term, the following equations describe the momentum balance (Te Chow, Maidment, \& Mays, 1962) (Equation 13 \& 14).
$\left.\frac{\partial u_{x}}{\partial t}\right|_{\text {steady state }}=0=g \frac{d z}{d x}+g \frac{d\left(\frac{1}{2} h^{2}\right)}{d x}-g n \frac{u_{x}|\vec{u}|}{h^{\frac{2}{3}}}$
$\left.\frac{\partial u_{y}}{\partial t}\right|_{\text {steady state }}=0=g \frac{d z}{d x}+g \frac{d\left(\frac{1}{2} h^{2}\right)}{d x}-g n \frac{u_{y}|\vec{u}|}{h^{\frac{2}{3}}}$
Where u is the velocity $\left(\mathrm{m} \mathrm{s}^{-1}\right), \mathrm{z}$ is the elevation of the terrain ( m ), h is the flow height ( m ), g is the gravitational acceleration ( $\mathrm{m} \mathrm{s}^{-2}$ ), and n is Manning's Surface roughness coefficient ( $\mathrm{s} \mathrm{m}^{-\frac{1}{3}}$ ). These equations lack the inertial part of the Saint-Venant equations. Such simplifications have been defended extensively in theoretical and modelling work using kinematic and diffusive wave equations in the literature (Miller, 1984). As a result of the missing terms, they can be solved analytically for the velocity $u$, when the elevation and water height fields are known (Equation 15).
$u_{x}=\sqrt{\frac{h^{\frac{3}{2}}}{n}\left(-\frac{d z}{d x}-\frac{\left.d\left(\frac{1}{2} h^{2}\right)\right)}{d x}\right)} \quad u_{y}=\sqrt{\frac{h^{\frac{3}{2}}}{n}\left(-\frac{d z}{d x}-\frac{d\left(\frac{1}{2} h^{2}\right)}{d x}\right)}$
Finally, a mass conservation equation can be applied to the flow heights. Iteratively updating flow height will finally reach a steady state, as increased water heights increase outflow and the flow heights converge to an equilibrium (Equation 16).
$h_{i+1}=h_{i}+d t\left(\frac{d\left(h_{i} u_{x}\right)}{d x}+\frac{d\left(h_{i} u_{y}\right)}{d y}+\max (0, R-I)\right)$
We apply these equations to the inverted flow height coming from the flow accumulation compensated for a partial steady-state. However, equation 10 shows that the assumed relationship
between flow height and discharge is non-linear, and flow heights in this steady-state are not conserved, while discharges are. For this reason, we adapt equation 16 to flow according to diffusive wave principles, but conserve discharge instead. Finally, we apply this equation instead (Equation 17).

$$
\begin{equation*}
\left(h_{i+1}\right)^{\frac{5}{3}}=\left(h_{i}\right)^{\frac{5}{3}}+d t\left(\frac{d\left(\left(h_{i}\right)^{\frac{5}{3}} u_{x}\right)}{d x}+\frac{d\left(\left(h_{i}\right)^{\frac{5}{3}} u_{y}\right)}{d y}+\max (0, R-I)\right) \tag{17}
\end{equation*}
$$

In order to improve computational speed, we employ a numerical scheme with gradually decreasing artificial velocity. That is, in case of small flow velocities in some locations, and high velocities in others, the global timestep must be small, resulting in many required steps to advect the material through the model domain. In the case of steady-state modelling, we can adapt out model to instead initially have a fixed ratio between flux and the water volume within a gridcell. During the simulation, this constant fraction is linearly altered to become the actual fraction. This helps move large volumes of water initially while maintaining accuracy in the final iterations.

### 2.5 Method summary

Thus, our final approach contains the following steps: i) run a minimal steady-state solver to find a stable directional velocity field and carry out flow accumulation on the velocity field to efficiently solve for steady-state discharge, ii) invert discharge to estimate steady-state flow height, iii) run a compensation scheme for the partial steady-state flow of the event. iv) Compensate for pressurebased inundation through an adaptive diffusive-wave solver. Additional features such as reservoirs and channels with confined 1D flow can be implemented with relative easy by adapting the flow accumulation algorithm.

### 2.6 Rainfall Selection

The steady-state algorithm requires, for each location, a single precipitation rate to function. Rainfall intensities might fluctuate, and lower precipitation might have a much longer duration compared to higher-intensities. In order to best represent an event, the duration $t$ and intensity $R$ might be chosen to maximize the product $R_{\text {tot }}=t R$ within the constraints of the temporal record.

### 2.7 Study Sites and Events

In this article, we verify the applicability and accuracy of the developed model on a set of three study-sites and events. These events have been chosen to represent some of the various types of context surrounding flood events.

The first study site is a watershed located on the South-East of the Caribbean island Dominica. Here, around the town of Grande-Bay, Category-5 hurricane Maria made landfall in autumn 2017. With over 500 mm of rainfall in 24 hours, flash floods destroyed vast parts of the island. The selected catchment is described by Lidar-based elevation data (resampled to 10 meters), Mannings surface roughness derived from field observations, the USGS field manual and a sentinel-2 based land use map. Rainfall data is available from Canefield airport. For a further description of the area and event, see also .(Briones, 2019; Van Den Bout \& Jetten, 2020)

The second event is a part of the Fella River basin, located in the Italian alps, with Ponteba chosen as the outlet. On august 29, 2003, an intense cloud-burst resulted in major flashfloods throughout the Fella basin, destroying houses and infrastructure throughout the steep valleys. Here again, mapped flood extent is available, in combination with LIDAR elevation data, resampled to 20 meters resolution. Additionally, land use and infiltration behavior was studied by . For a further description of the area and event, see also (Borga, Boscolo, Zanon, \& Sangati, 2007; Bout \& Jetten, 2018)

The third site is a river-segment located in central Tajikistan, just South of the capital Dushanbe. In this area, a 2016 precipitation event resulted in flooding along the Kafimigan river, just south of the capital Dushanbe. Here, 30-meter global SRTM elevation was filtered for high-frequency noise to improve quality of the terrain data. Mapped flood extents are available for a section of the river. Incoming discharge is provided as a boundary conditions on the upstream side of the river. We employ the discharge records for this area. The relevant return period discharge is provided as a boundary condition for both the presented SFFS method and the full dynamic simulation. For more information on the event and its impact, see also (van Westen, 2019)

The fourth and final study site is a segment of the River Maas, located in the central parts of the Netherlands. In this particular area, a circular levee-system (dijkring 41), protects a sub-sealevel region of land from water in the Maas and Waal river. High-resolution fully dynamic modelling has been carried out for various levee breaching scenario's. Here, we utilize one of these scenarios as a reference for our developed method. We employ a boundary condition on the eastern side of the Maas, based on the assumptions from the scenarios in the national flood defense program of the Netherlands (Alkema \& Middelkoop, 2005).
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-09.jpg?height=1215&width=1580&top_left_y=1060&top_left_x=238)

Figure 3 Hillshaded elevation data for the study sites; A) Fella river basin in Northern Italy, B) Grande-Bay catchment in SoutEast Dominica, C) Kafirnigan River just South of Dushanbe, D) Levee ring 41, between the Maas and Waal rivers in the Netherlands.

### 2.8 Hydrology and Calibration method

Hydrology was simulated identically for both the SFFS method and the full simulations. In the case of Grande-Bay and Fella, we employ a fixed infiltration percentage based on literature sources on the event. By making this choice, we attempt to provide a fair comparison of the methods, as both can
be linked to various more detailed hydrological systems that are beyond the scope of this work. For both the Dushanbe and Maas events, we assume infiltration and evapotranspiration during the event might be ignored. Calibration was carried out for both the presented method and the full dynamic flow simulations. A brute-force calibration approach was applied to the commonly chosen parameters. In this case, 6 parameter values were chosen on regular intervals between 50 and 150\% of original values. The presented method was calibrated on 3 parameters: event duration, event net precipitation (infiltration is already subtracted), and Mannings Surface roughness coefficient. The full dynamical simulation was calibrated on 2 parameters: Mannings Surface roughness coefficient and infiltration percentage.

## 3. Results

### 3.1 Application, Accuracy and Speed

Below, we show a comparison with full dynamic simulations and mapped flood extent for various flood events in different environmental settings around the word (Italy, Dominica, Tajikistan and the Netherlands). These events where chosen to cover a range of flood types (flash floods, riverine flooding, levee systems), data quality contexts (high-resolution lidar data at 10 meters resolution or global SRTM elevation at 30 meters resolution), and domain sizes (between 34 and 617 km 2 ). See the methodology and data section for a description of these areas, and the studied events.

Table 1 Accuracy and computation time results for both the presented SFFS method, and full dynamic simulation. Accuracy is shown as percentage of correctly labeled pixels: flood or no flood.

| \% Accuracy | UC Full (\%) | CAL Full (\%) | UC SFFS (\%) | CAL SFFS (\%) | Area (km2) | Grid cell size (m) | CT - Full (seconds)* | CT -SFFS (seconds)* | Sens - Full (\%)** | Sens - SFFS (\%)** |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Italy | 92.10 | 92.26 | 93.8 | 94.95 | 180 | 20 | 2.2 | 2901 | 12.3 | 11.2 |
| Dominica | 95.34 | 95.69 | 94.52 | 95.54 | 34.7 | 10 | 1.3 | 1178 | 6.3 | 8.4 |
| Tajikistan | 86.78 | 87.08 | 96.87 | 98.23 | 71.7 | 30 | 0.42 | 195 | - | - |
| Netherlands | 100 | 100 | 99.13 | 99.91 | 875 | 40 | 2.1 | 880 | - | - |
| St. Lucia | - | - | - | - | 617 | 10 | 47 | 29940 | - | - |

UC = Uncalibrated, CAL = Calibrated, Full = full dynamic simulation, SFFS = Super-Fast-Flood-Simulation, CT = Compute Time
*Average run-time per single simulation on AMD Threadripper 3970x, ** Sensitivity pertains to the average relative change in flood area compared to a relative change in input parameter
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-11.jpg?height=1612&width=1578&top_left_y=245&top_left_x=239)

Figure 4 Left) Maximum flow height for the presented SFFS method. Middle) Maximum flow height for full dynamic simulation. Right) Comparison of SFFS results and the observed flood extent. For the Maas flood (bottom), comparison is with reference high-resolution numerical simulation.

Over-all, the presented method is able to perform with an accuracy of $75.1 \%$, as compared to an average accuracy of $93.8 \%$ for the full simulations. The performance is roughly equal in those cases with good elevation, whereas the results are worse for the case in Tajikistan, where a low quality SRTM DEM was used. Computation time was, on average, reduced by two orders of magnitude (avg. 1514.5x). Despite the similarities in accuracy for the super-fast flood simulation and full dynamic flow simulation, there are aspects where the methods differ considerably. In many cases, elevation data contains hydrologically inconsistencies known as local depressions, often due to elevation model errors. Flood simulations suffer from these, as they influence total outflow and peak flow rates (Bout \& Jetten, 2018). The narrow streams feeding the fella river (Figure 4C, Italy study case) are poorly captured in the elevation data, and water is effectively captured. Our method solves this problem by automatically considering a hydrologically corrected dem when specified by the user.

The simulated events all feature highly extreme occurrences of precipitation or discharge. To verify behavior of the model in the context of small precipitation events, the calibrated models are validated on events with 10 times reduced precipitation input. Here, reference flow extents are not available, but reference simulations using full dynamic models are used instead.
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-12.jpg?height=903&width=1563&top_left_y=462&top_left_x=252)

Figure 5 A comparison of the presented SFFS method and full dynamical simulation for a smaller event $\left(1 / 10^{\text {th }}\right.$ the size of the event described earlier) for $A B C$ ) Dominica and DEF) Italy. A/D) SFFS maximum flow height results. B/E) Full simulation maximum flow height results. C/F) Comparison between SFFS and full dynamic simulation flood impact area.

Besides the most commonly used hazard information (peak flow height and peak flow velocity), other information can be extracted from the model, such as flood arrival time, compensation factor for partial steady-state, b-coefficient, velocity field and the flow accumulation. For a more detailed explanation of these variables, please refer to the methods section.
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-13.jpg?height=883&width=1582&top_left_y=244&top_left_x=237)

Figure 6 Additional outcomes obtained from the presented SFFS method for Grande-Bay on Dominica. A) Flow accumulation, which in the steady-state assumption equals discharge. B) Flood arrival time, C) Compensation factor for the partial steadystate of the event. See the methodology for further details on this. D) Velocity during peak flow.

### 3.2 Comparative Analysis

We compare our method with full dynamic Saint-Venant simulation, as well as popular methods for rapid flood hazard mapping: r.sim.water and r.terraflow. R.sim.water uses a stochastic particle-grid hybrid approach to map flow heights for a specified precipitation input. R.terraflow uses flow accumulation in multiple directions to estimate steady-state discharge.
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-14.jpg?height=909&width=1538&top_left_y=259&top_left_x=239)

Figure 7 Comparison of the presented method with full dynamics simulation, mapped flood extent (inventory), r.sim.water, and r.terraflow.

The results of the comparison (figure 7), show that our presented method correctly implements water dynamics, including pressure-driven flow paths. Both r.sim.water and r.terraflow are limited by their flow paths, and show significantly longer computation time.

Other methods in the literature that focus on fast flood simulation show distinct limitations compared to the SFFS method. Cellular automata can be leveraged for fast approximate flood height maps, and show a reduction in simulation time between 250 and 1100 times (Jamali et al., 2019). However, these methods are only partially based on physical principles, and require additional empirical constants to be calibrated. Because if this, they cannot be used as easily in alternative scenario's where physical parameters of the landscape change. Additionally, cellular automata have not been applied to flash floods and riverine flooding, and have not been shown to work well with precipitation as a water source. Machine-learning based methods have similarly shown potential for fast flood simulation by learning networks based on full simulation results (Kabir et al., 2020). Currently, extensive training on large datasets of fully-simulated scenarios is required. After training, these methods show a reduction of simulation time similar to our method, but do not show the general applicability (Chu, Wu, Wang, Nathan, \& Wei, 2020). These methods can not automatically adapt to new scenarios (e.g. implementation of levee-system, altered land use or application in another river-system). Such changes require expensive retraining of the neural networks.

In application to river systems, the method shows high accuracy in predicting spatial water heights in channel topography. For both high and low discharge in the Waal river, the new method predicts flow heights with a total flow height deviation of $4.6 \%$ for the high flow scenario and 4.3 percent for the low flow scenario (Figure 8).
![](https://cdn.mathpix.com/cropped/2025_06_10_8a9d2697df050576c042g-15.jpg?height=881&width=1488&top_left_y=302&top_left_x=284)

Figure 8 Comparison of simulated flow heights in the Waal river in the Netherlands for high discharge (top, $1200 \mathrm{~m} 3 / \mathrm{s}$ ) and low discharge (bottom, 240 m3/s)

### 3.3 Discussion

The OpenLISEM SFFS model is based on various assumptions that require thorough consideration in case of application, such as the invertibility of flow accumulation to flow heights. Despite these assumptions, the over-all performance of the method is excellent compared to a state-of-the-art implementation of full dynamic flow simulation. In particular in consideration of the computation time, which was on overage decreased by a factor 1514. The results of the simulation are limited as a SFFS method does not produce full dynamic output. However, the balance between quality, flexibility and compute time can be expected to benefit several common use-cases. The provided output (e.g. peak flow height, peak flow velocity, flood arrival time), are sufficient for a large portion of flood hazard studies. In hazard and risk assessment, estimation of annual risk is often directly carried out using peak flow heights, peak flow velocities, and vulnerability functions. It does remain important to note that the aim of the SFFS method is not to provide the most accurate flood hazard prediction. However, as long as the validity of the underlying assumptions are met, such as for our case studies, the application to risk reduction planning or early warning can be considered.

The computational time of the methods on consumer-level pc-hardware is an indication of new potential for flood hazard decision making. For areas smaller then 50 km 2 at 10 meters resolution, computational times are smaller than 10 seconds even on common laptops. This is fast enough that a web-platform or application could provide some interactivity to users, with fast feedback on the effect of certain risk reduction alternatives in flood characteristics, allowing for fast iteration and efficient workflows. For many of the input parameters, there is no need to recalculate the entire simulation. Instead, near-instant results might be obtained in case of changes to surface roughness or event duration. Additionally, results from similarly-sized events can be used as preconditioning input for the model, and reduce compute time more. Further potential is visible in the field of earlywarning systems. Running spatial rainfall input through flood simulations, taking into account ensembles of uncertain weather prediction, was a huge bottleneck but might now be possible (Bhola,

Leandro, \& Disse, 2018). Finally, probabilistic flood hazard and risk assessment, often requiring thousands of simulations, can be sped up to become practically applicable. Many alternative scenario's including altered land cover, reservoirs, flow barriers and climate change can be simulated in a fraction of the time.

## 4. Conclusions

Our SFFS model has the potential to alter the field of flood modelling. It shows two orders of magnitude of increase in simulation speed, while obtaining highly similar accuracy as full dynamic models in our presented case studies. With the reported increase in simulation speed, many avenues of research and application might be unlocked, from ensemble modelling for uncertainty, userinteractivity in web interfaces, or real-time modelling of large areas in early warning systems. Beyond that, the presented method still shows several points of potential improvement that the wider flood community might use to yield further improvements, such as the influence of water arrival time on peak flows.

## 5. Data and Code availability

The data and code for the presented methods has been made publicly available under a GLP-3 license as part of the LISEM project.

## 6. References

Alkema, D., \& Middelkoop, H. (2005). The influence of floodplain compartmentalization on flood risk within the Rhine-Meuse Delta. Natural hazards, 36(1-2), 125-145.
Bhola, P. K., Leandro, J., \& Disse, M. (2018). Framework for offline flood inundation forecasts for twodimensional hydrodynamic models. Geosciences, 8(9), 346.
Borga, M., Boscolo, P., Zanon, F., \& Sangati, M. (2007). Hydrometeorological analysis of the 29 August 2003 flash flood in the Eastern Italian Alps. Journal of hydrometeorology, 8(5), 10491067.

Bout, B., \& Jetten, V. (2018). The validity of flow approximations when simulating catchmentintegrated flash floods. Journal of hydrology, 556, 674-688.
Briones, F. (2019). The endless hurricane: documenting life in the shelters, after Maria hit Dominica. Disaster Prevention and Management: An International Journal.
Chu, H., Wu, W., Wang, Q., Nathan, R., \& Wei, J. (2020). An ANN-based emulation modelling framework for flood inundation modelling: Application, challenges and future directions. Environmental modelling \& software, 124, 104587.
de Saint-Venant, B. (1871). Theory of unsteady water flow, with application to river floods and to propagation of tides in river channels. French Academy of Science, 73, 148-154.
Delestre, O., Cordier, S., Darboux, F., Du, M., James, F., Laguerre, C., . . . Planchon, O. (2014). FullSWOF: A software for overland flow simulation. In Advances in hydroinformatics (pp. 221231): Springer.

Gibson, M. J., Savic, D. A., Djordjevic, S., Chen, A. S., Fraser, S., \& Watson, T. (2016). Accuracy and computational efficiency of 2D urban surface flood modelling based on cellular automata. Procedia engineering, 154, 801-810.
Jamali, B., Bach, P. M., Cunningham, L., \& Deletic, A. (2019). A Cellular Automata fast flood evaluation (CA-ffé) model. Water resources research, 55(6), 4936-4953.
Kabir, S., Patidar, S., Xia, X., Liang, Q., Neal, J., \& Pender, G. (2020). A deep convolutional neural network model for rapid prediction of fluvial flood inundation. Journal of hydrology, 590, 125481.

Kalyanapu, A. J., Shankar, S., Pardyjak, E. R., Judi, D. R., \& Burian, S. J. (2011). Assessment of GPU computational enhancement to a 2D flood model. Environmental modelling \& software, 26(8), 1009-1016.
Liang, Q., Du, G., Hall, J. W., \& Borthwick, A. G. (2008). Flood inundation modeling with an adaptive quadtree grid shallow water equation solver. Journal of Hydraulic Engineering, 134(11), 1603-1610.
Miller, J. E. (1984). Basic concepts of kinematic-wave models (2330-7102). Retrieved from
Mosavi, A., Ozturk, P., \& Chau, K.-w. (2018). Flood prediction using machine learning models: Literature review. Water, 10(11), 1536.
Rahman, A., Haddad, K., Zaman, M., Kuczera, G., \& Weinmann, P. (2011). Design flood estimation in ungauged catchments: a comparison between the probabilistic rational method and quantile regression technique for NSW. Australasian Journal of Water Resources, 14(2), 127-139.
Sanders, B. F. (2017). Hydrodynamic modeling of urban flood flows and disaster risk reduction. In Oxford research encyclopedia of natural hazard science.
Stelling, G. S., \& Verwey, A. (2006). Numerical flood simulation. Encyclopedia of hydrological sciences.
Te Chow, V., Maidment, D., \& Mays, L. (1962). Applied hydrology. Journal of Engineering Education, 308, 1959.
Van Den Bout, B., \& Jetten, V. (2020). Catchment-scale multi-process modeling with local time stepping. Environmental earth sciences, 79(8), 1-15.
van Westen, C. (2019). Procedure for the development of multi-hazard risk profiles at the district level in Tajikistan.

Yu, D., \& Lane, S. N. (2006). Urban fluvial flood modelling using a two-dimensional diffusion-wave treatment, part 2: development of a sub-grid-scale treatment. Hydrological Processes: An International Journal, 20(7), 1567-1583.

Zhao, H. (2005). A fast sweeping method for eikonal equations. Mathematics of computation, 74(250), 603-627.

