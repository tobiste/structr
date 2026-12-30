#' Bedding and cleavage data
#'
#' 16 bedding and cleavage orientations from Gray et al. (1980) to find best small and great circle
#'
#' @docType data
#'
#' @usage data('gray_example')
#'
#' @format An object of class `data.frame`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("gray_example")
#' head(gray_example)
"gray_example"

#' Intersection lineation data
#'
#' 84 intersection lineations from a folded metasedimentary sequence in the
#' Quetico Subprovince (Stephan et al., 2025)
#'
#' @docType data
#'
#' @usage data('example_lines_df')
#'
#' @references
#' Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M.,
#' Creaser, R., & Hollings, P. (2025). Going with the flow - Changes of
#' vorticity control gold enrichment in Archean shear zones
#' (Shebandowan Greenstone Belt, Superior Province, Canada).
#' Journal of Structural Geology, 201, 105542. \doi{10.1016/j.jsg.2025.105542}
#'
#' @format An object of class `data.frame`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("example_lines_df")
#' head(example_lines_df)
"example_lines_df"

#' Intersection lineations as "Line" object
#'
#' 84 intersection lineations from a folded metasedimentary sequence in the
#' Quetico Subprovince (Stephan et al., 2025)
#'
#' @docType data
#'
#' @usage data('example_lines')
#'
#' @references
#' Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M.,
#' Creaser, R., & Hollings, P. (2025). Going with the flow - Changes of
#' vorticity control gold enrichment in Archean shear zones
#' (Shebandowan Greenstone Belt, Superior Province, Canada).
#' Journal of Structural Geology, 201, 105542. \doi{10.1016/j.jsg.2025.105542}
#'
#' @format An object of class `Line`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("example_lines")
#' head(example_lines)
"example_lines"

#' Planes orientations data
#'
#' 200 foliation measurements from a folded metasedimentary sequence in the
#' Quetico Subprovince (Stephan et al., 2025)
#'
#' @docType data
#'
#' @usage data('example_planes_df')
#'
#' @references
#' Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M.,
#' Creaser, R., & Hollings, P. (2025). Going with the flow - Changes of
#' vorticity control gold enrichment in Archean shear zones
#' (Shebandowan Greenstone Belt, Superior Province, Canada).
#' Journal of Structural Geology, 201, 105542. \doi{10.1016/j.jsg.2025.105542}
#'
#' @format An object of class `data.frame`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("example_planes_df")
#' head(example_planes_df)
"example_planes_df"

#' Planes orientations as "Plane" objects
#'
#' 200 foliation measurements from a folded metasedimentary sequence in the
#' Quetico Subprovince (Stephan et al., 2025)
#'
#' @docType data
#'
#' @usage data('example_planes')
#'
#' @references
#' Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M.,
#' Creaser, R., & Hollings, P. (2025). Going with the flow - Changes of
#' vorticity control gold enrichment in Archean shear zones
#' (Shebandowan Greenstone Belt, Superior Province, Canada).
#' Journal of Structural Geology, 201, 105542. \doi{10.1016/j.jsg.2025.105542}
#'
#' @format An object of class `Plane`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("example_planes")
#' head(example_planes)
"example_planes"


#' Example of StraboSpot Project
#'
#' Strabospot project containing 347 foliation and stretching lineation
#' measurements from the Shebandowan Greenstone Belt and
#' Quetico Subprovince (Stephan et al., 2025)
#'
#' @docType data
#'
#' @usage data('strabo_prj')
#'
#' @references
#' Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M.,
#' Creaser, R., & Hollings, P. (2025). Going with the flow - Changes of
#' vorticity control gold enrichment in Archean shear zones
#' (Shebandowan Greenstone Belt, Superior Province, Canada).
#' Journal of Structural Geology, 201, 105542. \doi{10.1016/j.jsg.2025.105542}
#'
#' @format An object of class `strabo`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("strabo_prj")
#' head(strabo_prj)
"strabo_prj"


#' Example data set
#'
#' 80 Fault-slip orientations from Simon-Gomez ???
#'
#' @docType data
#'
#' @usage data('simongomez')
#'
#' @format An object of class `"Fault`
#' @keywords datasets
#' @family datasets
#' @examples
#' data("simongomez")
#' head(simongomez)
"simongomez"


#' Fault-Slip Data
#'
#' List of four different fault-slip data from Angelier (1990):
#'
#'  `"AVB"` (Agia Varvara, Crete, Greece), `"KAM"` (Kamogawa, Boso Peninsula, Central Japan),
#'  `"MD1"` (Arroyo Montado, Baja California, Mexico), and `"TYM"` (Tymbaki, Crete, Greece).
#'
#' @docType data
#'
#' @usage data('angelier1990')
#'
#' @references
#' Angelier, J. (1990). Inversion of field data in fault tectonics to obtain the
#'  regional stress-III. A new rapid direct inversion method by analytical means.
#'  Geophysical Journal International, 103(2), 363–376. \doi{10.1111/j.1365-246X.1990.tb01777.x}
#'
#' @format a list containing four objects, each of class `Fault`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("angelier1990")
#' head(angelier1990)
"angelier1990"


#' R/phi data
#'
#' Example strain data from Ramsay and Huber 1983
#'
#' @docType data
#'
#' @usage data('ramsay')
#'
#' @format An object of class `matrix`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("ramsay")
#' head(ramsay)
"ramsay"


#' 3D Strain Data I
#'
#' Example data from Holst and Fossen (1987) containing 3D strain data from 17 localities in the West Norwegian Caledonides.
#' The data gives the  difference of the  \eqn{\epsilon_1} and \eqn{\epsilon_2} (`e1e2`) and \eqn{\epsilon_2} and \eqn{\epsilon_3} (`e2e3`)
#' @docType data
#'
#' @usage data('holst')
#'
#' @format An object of class `matrix`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("holst")
#' head(holst)
"holst"


#' 3D Strain Data II
#'
#' Example data from J.R. Hossack (1968) containing 3D strain data from 81
#' localities from the Bygdin Conglomerate by the Upper Jotun Nappe. The data
#' gives the mean axial ratios (X, Y, Z) of the deformed pebbles.
#' Different to Hossack, here X is the longest axes, and Z the shortest.
#'
#' @docType data
#'
#' @usage data('hossack1968')
#'
#' @format An object of class `matrix`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("hossack1968")
#' head(hossack1968)
"hossack1968"

#' Vorticity from Rotated Porphyroclasts
#'
#' 194 measurements of aspect ratio and orientation (wrt. foliation) of rotated
#' porphyroclasts in a mylonitic, greenschist-grade metavolcanic rock from the
#' Shebandowan Greenstone Belt (Superior Province, Canada).
#' Sample HT-17-XZ from Stephan et al. (2025)
#'
#' @docType data
#'
#' @usage data('shebandowan')
#'
#' @references
#' Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M.,
#' Creaser, R., & Hollings, P. (2025). Going with the flow - Changes of
#' vorticity control gold enrichment in Archean shear zones
#' (Shebandowan Greenstone Belt, Superior Province, Canada).
#' Journal of Structural Geology, 201, 105542. \doi{10.1016/j.jsg.2025.105542}
#'
#' @format An object of class `data.frame`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("shebandowan")
#' head(shebandowan)
"shebandowan"


#' Fault-Slip Data from Northern Norway
#'
#' 198 measurements fault-slip measurements from a quarry in Røsand on the
#' Lofoten-Vesterålen archipelago in Northern Norway
#'
#' @docType data
#'
#' @usage data('osmundsen2010')
#'
#' @references
#' Osmundsen, P.T., Redfield, T.F., Hendriks, B.H.W., Bergh, S.G., Hansen, J.-A.,
#' Henderson, I.H.C., Dehls, J., Lauknes, T.R., Larsen, Y., Anda, E., Davidsen,
#' B., 2010. Fault-controlled Alpine topography in Norway. Journal of the
#' Geological Society 167, 83-98.
#'
#' @format An object of class `Pair`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("osmundsen2010")
#' head(osmundsen2010)
"osmundsen2010"


#' Fisher, Lewis, and Embleton dataset B1
#' 
#' Pole positions determined from the palaeomagnetic study of New Caledonian laterites
#' 
#' @docType data
#' 
#' @usage data('fisher_B1')
#' 
#' @references Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical analysis of spherical data.
#' 
#' @format An object of class `matrix`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("fisher_B1")
#' head(fisher_B1)
"fisher_B1"

#' Fisher, Lewis, and Embleton dataset B2
#' 
#' Measurements of magnetic remanence in specimens of Palaeozoic red-beds from Argentina
#' 
#' @docType data
#' 
#' @usage data('fisher_B2')
#' 
#' @references Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical analysis of spherical data.
#' 
#' @format An object of class `matrix`
#' @family datasets
#' @keywords datasets
#' @examples
#' data("fisher_B2")
#' head(fisher_B2)
"fisher_B2"