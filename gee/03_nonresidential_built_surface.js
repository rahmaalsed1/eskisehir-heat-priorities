/************************************************************
 URBLYS - residential vs non-residential built surface per cell
 Paste UNDER the revision script (it reuses CELLS, cells, CRS, FOLDER),
 press Run, then either click the link in the Console or run the task.
************************************************************/
var bs = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/2025');           // m2 of built surface per 100 m pixel
var builtImg = ee.Image.cat([
  bs.select('built_surface').rename('bs_total_m2'),
  bs.select('built_surface_nres').rename('bs_nres_m2')
]);
var bsStats = builtImg.reduceRegions({collection: cells, reducer: ee.Reducer.sum(),
                                      crs: CRS, scale: 100, tileScale: 4});

// Option 1: direct CSV download (click the link that appears in the Console)
print('URBLYS_cells_builtS', bsStats.getDownloadURL('CSV',
      ['cell_id', 'bs_total_m2', 'bs_nres_m2'], 'URBLYS_cells_builtS'));

// Option 2: export to Drive (Tasks tab -> RUN)
Export.table.toDrive({collection: bsStats, description: 'URBLYS_cells_builtS', folder: FOLDER,
  fileFormat: 'CSV', selectors: ['cell_id', 'bs_total_m2', 'bs_nres_m2']});

print('Share of non-residential built surface, all cells:',
      ee.Number(bsStats.aggregate_sum('bs_nres_m2')).divide(bsStats.aggregate_sum('bs_total_m2')));
