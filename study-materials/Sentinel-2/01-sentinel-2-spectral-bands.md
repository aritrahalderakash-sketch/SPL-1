Sentinel-2 Satellite and Spectral Bands
1. Introduction

Sentinel-2 is an Earth observation satellite mission developed by the European Space Agency (ESA). It provides multispectral satellite images that are useful for monitoring land, vegetation, water bodies, and environmental changes.

It is widely used in remote sensing, agriculture, land-cover classification, and flood monitoring.
2. Spectral Bands Used in This Project

This project uses four Sentinel-2 spectral bands:

Band
	

Name
	

Wavelength
	

Spatial Resolution

B02
	

Blue
	

490 nm
	

10 m

B03
	

Green
	

560 nm
	

10 m

B04
	

Red
	

665 nm
	

10 m

B08
	

Near Infrared (NIR)
	

842 nm
	

10 m
3. Importance of Each Band

    B02 (Blue): Provides information about surface reflectance.
    B03 (Green): Used with the NIR band to calculate NDWI.
    B04 (Red): Used with the NIR band to calculate NDVI.
    B08 (NIR): Helps distinguish water bodies and vegetation.

4. Application in Flood Detection

Spectral bands help identify water bodies through mathematical indices.
Normalized Difference Water Index (NDWI)

NDWI is used to identify and analyze water bodies.

Formula:

NDWI = (Green - NIR) / (Green + NIR)
Normalized Difference Vegetation Index (NDVI)

NDVI is used to analyze vegetation characteristics.

Formula:

NDVI = (NIR - Red) / (NIR + Red)
5. Dataset Used in This Project

The project uses Sentinel-2 satellite images from two different dates:

    Pre-flood image: 2019-01-09
    Post-flood image: 2019-01-14

Each date contains four spectral bands: B02, B03, B04, and B08.
6. Role in the Flood Detection Project

The Sentinel-2 images are used to:

    Read multispectral satellite data.
    Calculate NDWI and NDVI.
    Generate pre-flood and post-flood water maps.
    Compare water coverage between two dates.
    Identify newly detected water areas.

7. Conclusion

Understanding Sentinel-2 satellite imagery and its spectral bands is an important foundation for this flood detection project. The selected bands provide the spectral information required for water detection, vegetation analysis, and flood-related change detection.
