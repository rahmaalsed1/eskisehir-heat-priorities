"""
URBLYS - fix map symbology and scale bars in QGIS (QGIS 3.16+).

How to run:
  1. Open your URBLYS QGIS project (with the LST, NDVI and HPI layers and print layouts).
  2. Plugins > Python Console > Show Editor > Open this file > Run.
  3. Check each layout, then export again (Layout > Export as Image, 300 dpi).

What it does:
  - LST and Heat Priority Index: red = HIGH, blue = LOW (currently the reverse).
    LST uses a 2-98 % cumulative-cut stretch so the reservoir and outliers
    do not compress the colour range.
  - NDVI: green = high, brown/red = low (already correct; kept, only re-applied).
  - Scale bars in every layout: kilometres, 0 decimal places, fixed segments.
  - Renames layers so the legend shows a readable title instead of the file name.
A backup copy of the project is saved before any change.
"""

from qgis.core import (
    QgsProject, QgsRasterLayer, QgsStyle, QgsColorRampShader, QgsRasterShader,
    QgsSingleBandPseudoColorRenderer, QgsRasterBandStats, QgsRectangle,
    QgsLayoutItemScaleBar, QgsUnitTypes, QgsScaleBarSettings,
    QgsBasicNumericFormat,
)
import shutil, os

project = QgsProject.instance()

# ---------------------------------------------------------------- backup
path = project.fileName()
if path:
    backup = os.path.splitext(path)[0] + "_backup_before_fix" + os.path.splitext(path)[1]
    shutil.copyfile(path, backup)
    print("Backup saved:", backup)

# ---------------------------------------------------------------- settings
# key: text found in the layer name -> (legend title, ramp name, invert ramp?, use 2-98 % cut?)
RULES = {
    "LST":                  ("Land surface temperature (°C)", "Spectral", True,  True),
    "Heat_Priority":        ("Heat priority index (0-1)",     "Spectral", True,  False),
    "NDVI":                 ("NDVI",                          "RdYlGn",   False, True),
    "Vegetation_Deficit":   ("Vegetation deficit (0-1)",      "Spectral", True,  False),
}
SKIP_WORDS = ["Normalized"]      # leave helper layers such as LST_Normalized untouched


def value_range(layer, cut):
    prov = layer.dataProvider()
    if cut:
        try:
            lo, hi = prov.cumulativeCut(1, 0.02, 0.98, QgsRectangle(), 250000)
            return lo, hi
        except Exception as e:
            print("  cumulative cut unavailable, using min/max:", e)
    st = prov.bandStatistics(1, QgsRasterBandStats.Min | QgsRasterBandStats.Max)
    return st.minimumValue, st.maximumValue


def restyle(layer, title, ramp_name, invert, cut):
    lo, hi = value_range(layer, cut)
    ramp = QgsStyle().defaultStyle().colorRamp(ramp_name)
    if invert:
        ramp.invert()
    fcn = QgsColorRampShader(lo, hi)
    fcn.setColorRampType(QgsColorRampShader.Interpolated)
    fcn.setSourceColorRamp(ramp.clone())
    fcn.classifyColorRamp(9, 1, QgsRectangle(), layer.dataProvider())
    shader = QgsRasterShader()
    shader.setRasterShaderFunction(fcn)
    renderer = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, shader)
    renderer.setClassificationMin(lo)
    renderer.setClassificationMax(hi)
    layer.setRenderer(renderer)
    layer.setName(title)
    layer.triggerRepaint()
    print(f"  styled '{title}': {lo:.3f} to {hi:.3f}  (ramp {ramp_name}, inverted={invert})")


print("\n=== Raster layers ===")
for lyr in list(project.mapLayers().values()):
    if not isinstance(lyr, QgsRasterLayer):
        continue
    name = lyr.name()
    if any(w in name for w in SKIP_WORDS):
        print("skip:", name)
        continue
    for key, (title, ramp, inv, cut) in RULES.items():
        if key.lower() in name.lower():
            print("layer:", name)
            restyle(lyr, title, ramp, inv, cut)
            break

# ---------------------------------------------------------------- scale bars
print("\n=== Layout scale bars ===")
for layout in project.layoutManager().layouts():
    for item in layout.items():
        if isinstance(item, QgsLayoutItemScaleBar):
            item.setUnits(QgsUnitTypes.DistanceKilometers)
            item.setUnitLabel("km")
            item.setMapUnitsPerScaleBarUnit(1000)
            item.setSegmentSizeMode(QgsScaleBarSettings.SegmentSizeFixed)
            item.setNumberOfSegmentsLeft(0)
            item.setNumberOfSegments(4)
            item.setUnitsPerSegment(5)          # 0-5-10-15-20 km
            try:
                fmt = QgsBasicNumericFormat()
                fmt.setNumberDecimalPlaces(0)
                fmt.setShowTrailingZeros(False)
                item.setNumericFormat(fmt)
            except Exception as e:
                print("  numeric format not supported in this QGIS version:", e)
            item.update()
            print(f"  fixed scale bar in layout '{layout.name()}'")
    layout.refresh()

print("\nDone. Review each layout, then save the project (Ctrl+S).")
