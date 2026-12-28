"""Published uncertainties and correlations of every usable orbit of the survey stars."""
from gecat import *
cols='solution_type,bit_index,correlations,parallax_error,period,period_error,eccentricity,eccentricity_error,t_periastron,t_periastron_error,a_thiele_innes_error,b_thiele_innes_error,f_thiele_innes_error,g_thiele_innes_error,semi_major_axis_error,inclination_error,arg_periastron_error,pos_ascending_node_error,ecosw_error,esinw_error,tuwe,flags'
u=query('all-errors',"SELECT DISTINCT "+','.join('o.'+c for c in ('source_id,'+cols).split(','))+" FROM gaiadr4.gaia_exoplanet_candidates c JOIN gaiadr4.nss_two_body_orbit o ON c.source_id=o.source_id")
