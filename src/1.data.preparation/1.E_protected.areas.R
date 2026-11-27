##################################################################################
# Author: Gabriele Midolo
# Email: midolo@fzp.czu.cz
##################################################################################

# Description: Prepare protected area status at sites

##################################################################################

### load packages
suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(terra)
  library(mapview)
  library(rnaturalearth)
})


#### 1. Extract data ####

# path to save predictors data
pth2predictors <- 'data/predictors/'
if (!dir.exists(pth2predictors)) {dir.create(pth2predictors)}

# path to save protected data metadata
pth2pas <- 'data/protected_areas/'
if (!dir.exists(pth2pas)) {dir.create(pth2pas)}

# version name to append to the file name (corresponds to EVA&GRACE_....csv files)
version_name = '20260202'

### load resurvey metadata
hea <- paste0('data/raw_veg_data/EVA&GRACE_header_', version_name, '.csv') %>%
  read_csv(show_col_types = F)

hea$country <- ifelse(hea$EVA_country == 'Austria', 'AT', 'CZSK')

# spatial data
hea_sp <- hea %>%
  st_as_sf(coords = c('lon', 'lat'), crs = 'WGS84', remove = F) %>%
  st_transform(
    'data/landscape/buffer_union_shape.rds' %>%
      read_rds() %>%
      st_crs() # use CRS in shape file (ETRS89-extended / LAEA Europe)
  )

hea_buf <- hea_sp %>%
  mutate(geometry = st_buffer(geometry, 10000))

# load pas
pa.file <- paste0(
  'C:/Users/', Sys.getenv('USERNAME'), '/OneDrive - CZU v Praze/czu/wdpa.emma/data/wetransfer_wdpa_eu_041224_2026-01-20_0840/wdpa_eu_041224/wdpa_eu_041224.shp'
)

pas_crop <- pa.file %>%
  read_sf() %>%
  st_crop(st_transform(hea_buf, crs = st_crs(.)))

plot(select(pas_crop, geometry, IUCN_CA))

# export pas crop layer as .rds
pas_crop %>%
  write_rds(paste0(pth2pas, 'protected_areas.rds'), compress = 'gz')

# load subset of stricter PAs
pa.inclusion.check <- read_csv(paste0(pth2pas, 'pa.file_GRACE_edit.csv'), show_col_types = F) %>%
  select(1:5) %>%
  setNames(c('IUCN_CA', 'DESIG', 'DESIG_E', 'in_grace', 'strict_protected'))

# exclude polygons with no grace join
pas_crop_grace <- pas_crop %>% st_filter(hea_sp %>% filter(resurvey == 1) %>% st_transform(st_crs(pas_crop)))

# join subset
pas_crop <- pas_crop %>%
  left_join(pa.inclusion.check, by = join_by(DESIG, DESIG_E, IUCN_CA)) %>% 
  mutate(strict_protected=as.factor(strict_protected))
# # remove SK-side Biele Karpaty
# pas_crop$strict_protected <- ifelse(pas_crop$NAME == 'Biele Karpaty', 0, pas_crop$strict_protected)

mapview(pas_crop, zcol='strict_protected') + mapview(hea_sp %>% filter(resurvey == 1))

# polygon PAs excluded
pas_crop_ex <- pas_crop %>%
  filter(strict_protected == 0)

# polygon PAs to keep
pas_crop_ss <- pas_crop %>%
  filter(strict_protected == 1)

## extract PA at site (All vs Restricted)
extract_pa_sites <- function(sp_data, pa_subset) {
  res_intersect <- st_intersection(sp_data, pa_subset)
  res_intersect <- res_intersect %>% 
    select(resurvey, plot_id, geometry, DESIG, DESIG_E, IUCN_CA, STATUS_)
  
  res_na <- sp_data %>% 
    anti_join(st_drop_geometry(res_intersect), c('resurvey', 'plot_id')) %>%
    select(resurvey, plot_id, geometry) %>%
    mutate(IUCN_CA = as.character(NA))
  
  res_intersect %>%
    bind_rows(res_na) %>%
    st_drop_geometry()
}

hea_sp_trans <- hea_sp %>% st_transform(crs = st_crs(pas_crop))

hea_pa <- extract_pa_sites(hea_sp_trans, pas_crop)
table(hea_pa$IUCN_CA)
table(hea_pa$DESIG_E)
table(hea_pa$DESIG)
glimpse(hea_pa)

hea_pa_restricted <- extract_pa_sites(hea_sp_trans, pas_crop_ss)
table(hea_pa_restricted$IUCN_CA)
glimpse(hea_pa_restricted)

### final protected areas
pa_data <- hea_pa %>%
  mutate(pa_site = ifelse(!is.na(IUCN_CA), 1, 0)) %>%
  left_join(
    hea_pa_restricted %>%
      mutate(pa_site_restrict = ifelse(!is.na(IUCN_CA), 1, 0)) %>%
      select(-IUCN_CA, -DESIG, -DESIG_E, -STATUS_),
    by = c('resurvey', 'plot_id')
  )
glimpse(pa_data)

pa_data %>% left_join(hea) %>% filter(resurvey==1) %>% ungroup() %>% group_by(country,pa_site_restrict) %>% summarise(n=n())
pa_data %>% left_join(hea) %>% filter(resurvey==1) %>% ungroup() %>% group_by(country,pa_site) %>% summarise(n=n())

# # Check pa data year status in final dataset
# final_dat <- read_csv('data/model_data/model_input_data.csv', show_col_types = FALSE) 
# 
# hea_pa_restricted %>%
#   filter(resurvey == 1, !is.na(IUCN_CA)) %>%
#   group_by(plot_id) %>%
#   summarise(desig_year = if (all(is.na(STATUS_))) NA_real_ else min(STATUS_, na.rm = TRUE)) %>%
#   left_join(final_dat %>% distinct(plot_id, historic_sampling_year, rsrv_sampling_year)) %>%
#   summarise(n = n(),
#             prop_missing_year = mean(is.na(desig_year)),
#             prop_after_hist   = mean(desig_year > historic_sampling_year, na.rm = TRUE),
#             median_yrs_prot_at_resurvey = median(rsrv_sampling_year - desig_year, na.rm = TRUE))


# export
pa_data %>%
  select(-STATUS_) %>%
  write_csv(
    paste0(pth2predictors, 'pa_', version_name, '.csv.gz')
  )


#### 2. Plotting ####

# Base country polygons and border lines
countries <- ne_countries(scale = 50, returnclass = 'sf')
at <- countries %>% filter(iso_a3 == 'AUT')
cz <- countries %>% filter(iso_a3 == 'CZE')
sk <- countries %>% filter(iso_a3 == 'SVK')
de <- countries %>% filter(iso_a3 == 'DEU')

czsk <- st_union(cz, sk)

crs_metric <- 3035
at_proj <- st_transform(st_geometry(at), crs_metric)
cz_proj <- st_transform(st_geometry(cz), crs_metric)
sk_proj <- st_transform(st_geometry(sk), crs_metric)

at_proj_buff <- st_buffer(at_proj, dist = 100)
at_cz_border_proj <- st_intersection(at_proj_buff, cz_proj)
at_sk_border_proj <- st_intersection(at_proj_buff, sk_proj)
buffer_50km_proj <- st_buffer(at_cz_border_proj, dist = 50000)

crs_wgs84 <- 4326
buffer_50km <- st_transform(buffer_50km_proj, crs_wgs84)

at_trimmed   <- st_crop(at, buffer_50km)
czsk_trimmed <- st_crop(czsk, buffer_50km)

pas_crop_ss_tr <- st_transform(pas_crop_ss, crs_wgs84)
pas_crop_tr    <- st_transform(pas_crop, crs_wgs84)

# resurvey site points, reprojected to WGS84 for mapping
sites_pts <- hea_sp %>%
  filter(resurvey == 1) %>%
  st_transform(crs_wgs84) %>%
  select(plot_id, country, geometry)

# Category levels, strict -> loose -> international -> "not protected".
pa_levels <- c(
  'National Park',
  'Strict Nature Reserve / Monument',
  'Protected Landscape Area',
  'Natura 2000 (Habitats/Birds Directive)',
  'International Designation (Ramsar/Biosphere)',
  'Private / Contract Protected Area',
  'Buffer Zone',
  'Not Protected'
)

pa_colors <- c(
  'National Park' = '#1a9850',
  'Strict Nature Reserve / Monument' = '#66bd63',
  'Protected Landscape Area' = '#fdae61',
  'Natura 2000 (Habitats/Birds Directive)' = '#41b6c4',
  'International Designation (Ramsar/Biosphere)' = 'royalblue',
  'Private / Contract Protected Area' = '#c51b8a',
  'Buffer Zone' = '#bdbdbd',
  'Not Protected' = 'white'
)

# Categorize DESIG/DESIG_E into meaningful, data-driven groups

categorize_pa <- function(df) {
  df %>%
    st_transform(4326) %>%
    st_make_valid() %>%   
    mutate(pa_group = case_when(
      # Buffer zones around a reserve/monument -> not core protection
      str_detect(DESIG_E, regex('Buffer Zone', ignore_case = TRUE)) ~
        'Buffer Zone',
      
      # National Parks (IUCN II)
      str_detect(DESIG_E, regex('National Park', ignore_case = TRUE)) ~
        'National Park',
      
      # Strict nature reserves & monuments (IUCN Ia/III/IV)
      str_detect(DESIG_E, regex(
        'National Nature Reserve|National Nature Monument|Nature Monument|Nature Reserve|Protected feature|protected biotopes|Ecological Development Area',
        ignore_case = TRUE
      )) ~ 'Strict Nature Reserve / Monument',
      
      # Protected landscape-level designations (IUCN V)
      str_detect(DESIG_E, regex(
        'Landscape Protection Area|Protected Landscape Area|Protected Landscape Section|Nature Park',
        ignore_case = TRUE
      )) ~ 'Protected Landscape Area',
      
      # EU Natura 2000 network (designation-based, not IUCN-classified)
      str_detect(DESIG_E, regex(
        'Habitats Directive|Birds Directive|Community Importance|Special Areas of Conservation|Special Protection Area',
        ignore_case = TRUE
      )) ~ 'Natura 2000 (Habitats/Birds Directive)',
      
      # International conventions/programmes
      str_detect(DESIG_E, regex(
        'Ramsar|UNESCO|Biosphere',
        ignore_case = TRUE
      )) ~ 'International Designation (Ramsar/Biosphere)',
      
      # Private/contractual protected sites (IUCN IV, weaker legal status)
      str_detect(DESIG_E, regex(
        'Contract Protected Area|Protected Site',
        ignore_case = TRUE
      )) ~ 'Private / Contract Protected Area',
      
      TRUE ~ NA_character_
    ),
    pa_group = factor(pa_group, levels = pa_levels))
}

pas_combined <- bind_rows(
  categorize_pa(pas_crop_ss) %>% mutate(Panel = 'A) Protected Areas (Strict Protection; main analyses)'),
  categorize_pa(pas_crop)    %>% mutate(Panel = 'B) Protected Areas (All Designations; sensitivity)')
)

# unmatched_desig <- pas_combined %>%
#   st_drop_geometry() %>%
#   filter(is.na(pa_group)) %>%
#   distinct(DESIG, DESIG_E)
# if (nrow(unmatched_desig) > 0) {
#   warning('Unclassified DESIG_E values found -- update categorize_pa():\n',
#           paste(unmatched_desig$DESIG_E, collapse = '\n'))
# }

# classify each resurvey site's protection status per panel

classify_sites <- function(points_sf, polygons_sf) {

  old_s2 <- sf_use_s2()
  sf_use_s2(FALSE)
  on.exit(sf_use_s2(old_s2), add = TRUE)
  
  st_join(points_sf, select(st_make_valid(polygons_sf), pa_group), join = st_intersects, left = TRUE) %>%
    st_drop_geometry() %>%
    mutate(.rank = ifelse(is.na(pa_group), Inf, as.integer(pa_group))) %>%
    group_by(plot_id) %>%
    slice_min(.rank, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(plot_id, pa_group)
}

sites_combined <- bind_rows(
  sites_pts %>%
    left_join(classify_sites(sites_pts, filter(pas_combined, Panel == 'A) Protected Areas (Strict Protection; main analyses)')), by = 'plot_id') %>%
    mutate(Panel = 'A) Protected Areas (Strict Protection; main analyses)'),
  sites_pts %>%
    left_join(classify_sites(sites_pts, filter(pas_combined, Panel == 'B) Protected Areas (All Designations; sensitivity)')), by = 'plot_id') %>%
    mutate(Panel = 'B) Protected Areas (All Designations; sensitivity)')
) %>%
  mutate(
    pa_group = ifelse(is.na(as.character(pa_group)), 'Not Protected', as.character(pa_group)),
    pa_group = factor(pa_group, levels = pa_levels)
  )

# quick check on how many resurvey sites are protected vs not, per panel
sites_combined %>% st_drop_geometry() %>% count(Panel, pa_group)

# single faceted plot, with resurvey sites overlaid
fplot_pa <- ggplot() +
  geom_sf(data = at_trimmed, fill = 'gray95', color = 'gray70', linewidth = 0.4) +
  geom_sf(data = czsk_trimmed, fill = 'gray95', color = 'gray70', linewidth = 0.4) +
  geom_sf(data = pas_combined, aes(fill = pa_group), color = NA, alpha = 0.65) +
  geom_sf(data = buffer_50km, fill = NA, color = 'black', linetype = 'dashed', linewidth = 0.6) +
  geom_sf(data = st_transform(at_cz_border_proj, crs_wgs84), color = 'gray50', linewidth = 0.8) +
  geom_sf(data = st_transform(at_sk_border_proj, crs_wgs84), color = 'gray50', linewidth = 0.8) +
  geom_sf(
    data = sites_combined, aes(fill = pa_group),
    shape = 21, color = 'black', size = 1.6, stroke = 0.5
  ) +
  scale_fill_manual(name = 'Protection Category', values = pa_colors, drop = FALSE) +
  facet_wrap(~ Panel, ncol = 1) +
  theme_minimal() +
  coord_sf(
    xlim = st_bbox(buffer_50km)[c('xmin', 'xmax')],
    ylim = st_bbox(buffer_50km)[c('ymin', 'ymax')],
    expand = FALSE, crs = crs_wgs84
  ) +
  guides(fill = guide_legend(override.aes = list(alpha = 1, shape = 21, colour = 'black'), ncol = 2, byrow = FALSE)) +
  theme(
    plot.caption = element_text(size = 7, hjust = 0, color = 'gray30'),
    axis.title = element_blank(),
    legend.position = 'bottom',
    legend.box = 'vertical',
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9, face = 'bold'),
    legend.direction = 'vertical',
    strip.text = element_text(size = 9.5, face = 'bold', hjust = 0)
  )
fplot_pa

# save final figure output
ggsave('fig/SI_protected_areas_comparison.png', plot = fplot_pa, width = 5.3, height = 6.25, dpi = 600, bg = 'white')
