---
layout: post
title: Fires in the Llanos
category: curiosities
description: "Three fires in Colombia, as seen from my airplane window and from space."
image:
  path: /assets/llanos/flight.png
  width: 2560
  height: 1584
---

I was supposed to fly from Houston to Rio de Janeiro on the evening of December 23. After my flight was canceled, I didn’t get off the ground until [1:24 p.m. the next day](https://www.flightstats.com/v2/flight-details/UA/129?year=2026&month=12&date=23&flightId=1426601404) and ended up spending Christmas Eve aboard [United flight UA129](https://www.flightradar24.com/data/playback/431de970).

About four hours into the flight, I looked out the window and noticed what seemed to be three orange arcs below the plane’s right wing.

<div style="display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px 6px;text-align:center">
  <figure style="margin:0">
    <a href="/assets/llanos/arcs.webp"><img src="/assets/llanos/arcs.webp" width="1536" height="2040" style="height:auto" alt="Three groups of orange arcs below the right wing, with a strip of daylight on the horizon." /></a>
    <figcaption><small>Photo 1 · <time datetime="2026-12-24T18:35:42.451-05:00">18:35:42</time></small></figcaption>
  </figure>
  <figure style="margin:0">
    <a href="/assets/llanos/detail.webp"><img src="/assets/llanos/detail.webp" width="1536" height="2040" style="height:auto" alt="Close-up of a long, curved line of fire and several shorter arcs." /></a>
    <figcaption><small>Photo 2 · <time datetime="2026-12-24T18:35:53.143-05:00">18:35:53</time></small></figcaption>
  </figure>
  <figure style="margin:0">
    <a href="/assets/llanos/fires.webp"><img src="/assets/llanos/fires.webp" width="1536" height="2040" style="height:auto" alt="A wider view of the curved line, with two other groups of lights above it." /></a>
    <figcaption><small>Photo 3 · <time datetime="2026-12-24T18:35:56.913-05:00">18:35:57</time></small></figcaption>
  </figure>
  <figure style="margin:0">
    <a href="/assets/llanos/wing.webp"><img src="/assets/llanos/wing.webp" width="1536" height="2040" style="height:auto" alt="The fires below the lit wingtip and the last light on the horizon." /></a>
    <figcaption><small>Photo 4 · <time datetime="2026-12-24T18:36:26.453-05:00">18:36:26</time></small></figcaption>
  </figure>
</div>

They looked like fires. I was curious, so when I got home to Brazil the next day, I decided to check satellite images of the area taken around the time we flew over it. Matching the timestamps in the photos’ metadata to [UA129’s flight track on FlightStats](https://www.flightstats.com/v2/flight-tracker/UA/129?year=2026&month=12&date=23) indicated that the plane was near Puerto Gaitán, in the department of Meta.[^1]

The [GOES-19 infrared scan](https://noaa-goes19.s3.amazonaws.com/ABI-L2-CMIPF/2026/358/23/OR_ABI-L2-CMIPF-M6C07_G19_s20263582330206_e20263582339525_c20263582339577.nc) from 18:30 to 18:39 shows three hot spots around Puerto Gaitán, all on my side of the plane. On the map below, the dashed lines indicate the ground distance from each hot spot to the plane’s position when I took the first photo.

[![Four black dots mark the estimated positions of UA129 as it flew southeast past Puerto Gaitán. The orange dots mark hot spots A, B and C, about 20, 28 and 43 km from point 1, respectively. In the inset, the diamond labeled “GPS” lies about 400 km northwest of the dot labeled “Photos.”](/assets/llanos/flight.png)](/assets/llanos/flight.png)
<small>Dots 1–4 mark our positions for each photo. Times are local to Colombia. The plane shows our direction of travel. The open circle marks Puerto Gaitán and the diamond in the inset marks the location recorded by my phone 25 minutes earlier. Municipal boundaries adapted from DANE (2020) via [geoBoundaries](https://www.geoboundaries.org/api/current/gbOpen/COL/ADM2/) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).</small>

GOES-19 [flagged only B as a fire](https://developers.google.com/earth-engine/datasets/catalog/NOAA_GOES_19_FDCF) in that scan, but at 01:18 on Christmas Day, [VIIRS aboard NOAA-20](https://dataserver-coids.inpe.br/queimadas/queimadas/focos/csv/diario/America_Sul/focos_diario_20261225.csv) detected fire within 1.2 km of each of the three points.

[![GOES-19 infrared images overlaid with 7, 1 and 11 VIIRS fire pixels within 3 km of A, B and C, respectively.](/assets/llanos/satellites.png)](/assets/llanos/satellites.png)
<small>The white circles mark individual VIIRS fire pixels. The numbers in parentheses indicate how many lie within 3 km of each point. A single fire can cover several pixels.</small>

When I took the photos, Puerto Gaitán and neighboring Puerto López were two of just three municipalities in Meta under a [red alert for wildfires](https://www.ideam.gov.co/file-download/download/public/25524#page=11), which makes me think the orange arcs I saw were indeed fires.

December marks the start of the [dry season](https://doi.org/10.1111/gcb.16069) in this part of the [Colombian Llanos](https://www.defensoria.gov.co/web/guest/-/defensoria-monitoreo-incendios-forestales-regiones-criticas), where some ranchers [burn dry grass](https://doi.org/10.14483/2256201X.20126) so their cattle can graze on the new shoots. At the time, [Meta’s ban on open burning](https://cormacarena.micolombiadigital.gov.co/sites/cormacarena/content/files/001803/90131_circular-fenomeno-del-nino-2026-2.pdf#page=2) included [controlled burns](https://periodicodelmeta.com/preocupacion-por-aumento-de-quemas-e-incendios-forestales-en-la-periferia-de-villavicencio/).[^2] I suspect the fires I saw from the plane were illegal pasture burns.

---
{: data-content="footnotes"}

[^1]: Google Photos placed all four pictures near Brisas de Yanacué, some 400 km back along our route (see the diamond labeled “GPS” in the inset). When I checked the metadata, I noticed that the GPS coordinates had a timestamp of their own. My phone had recorded them at 23:10:43 UTC (18:10:43 in Colombia), almost exactly 25 minutes before I took the first photo. I therefore used UA129’s flight track on FlightStats to determine where the plane was at the time of each photo.

[^2]: In October, a committee in Colombia’s House of Representatives [approved](https://www.infobae.com/colombia/2026/10/28/aprobado-en-primer-debate-el-proyecto-que-busca-reforzar-la-prevencion-de-incendios-forestales-en-colombia/) a [bill](https://www.camara.gov.co/manejo-integral-del-fuego) that would allow ranchers to burn pasture with prior authorization.
