#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <float.h>
#include <sys/stat.h>
#include <errno.h>

#include "gdal.h"
#include "cpl_conv.h"

#define DATE_COUNT 2
#define BAND_COUNT 4
#define EXPECTED_WIDTH 512
#define EXPECTED_HEIGHT 512
#define GEO_TOLERANCE 1e-8
#define OTSU_BINS 256

#define KMEANS_K 2
#define KMEANS_MAX_ITER 100
#define KMEANS_TOLERANCE 1e-8

#define SAMPLE_WIDTH 20
#define SAMPLE_HEIGHT 20

enum
{
    BLUE,
    GREEN,
    RED,
    NIR
};

const char *dates[DATE_COUNT] =
{
    "2019-01-09",
    "2019-01-14"
};

const char *bandNames[BAND_COUNT] =
{
    "B02 (Blue)",
    "B03 (Green)",
    "B04 (Red)",
    "B08 (NIR)"
};

const char *filePaths[DATE_COUNT][BAND_COUNT] =
{
    {
        "dataset/S2_2019-01-09_B02.tif",
        "dataset/S2_2019-01-09_B03.tif",
        "dataset/S2_2019-01-09_B04.tif",
        "dataset/S2_2019-01-09_B08.tif"
    },
    {
        "dataset/S2_2019-01-14_B02.tif",
        "dataset/S2_2019-01-14_B03.tif",
        "dataset/S2_2019-01-14_B04.tif",
        "dataset/S2_2019-01-14_B08.tif"
    }
};

/* INPUT VALIDATION */

int closeEnough(double a, double b)
{
    if (!isfinite(a) || !isfinite(b))
        return 0;

    return fabs(a - b) <= GEO_TOLERANCE;
}

int sameProjection(
    GDALDatasetH reference,
    GDALDatasetH current)
{
    const char *p1 = GDALGetProjectionRef(reference);
    const char *p2 = GDALGetProjectionRef(current);

    if (p1 == NULL || p2 == NULL)
        return 0;

    if (p1[0] == '\0' || p2[0] == '\0')
        return 0;

    return strcmp(p1, p2) == 0;
}

int readTransform(
    GDALDatasetH dataset,
    double transform[6])
{
    if (GDALGetGeoTransform(dataset, transform) != CE_None)
        return 0;

    for (int i = 0; i < 6; i++)
    {
        if (!isfinite(transform[i]))
            return 0;
    }

    double determinant =
        transform[1] * transform[5] -
        transform[2] * transform[4];

    if (!isfinite(determinant) ||
        fabs(determinant) < 1e-15)
        return 0;

    return 1;
}

int sameTransform(
    const double reference[6],
    const double current[6])
{
    for (int i = 0; i < 6; i++)
    {
        if (!closeEnough(reference[i], current[i]))
            return 0;
    }

    return 1;
}

void calculateCorner(
    const double transform[6],
    double pixel,
    double line,
    double *x,
    double *y)
{
    *x = transform[0] +
         pixel * transform[1] +
         line * transform[2];

    *y = transform[3] +
         pixel * transform[4] +
         line * transform[5];
}

int sameExtent(
    const double referenceTransform[6],
    const double currentTransform[6],
    int width,
    int height)
{
    double pixelCorners[4] =
    {
        0.0, (double)width, (double)width, 0.0
    };

    double lineCorners[4] =
    {
        0.0, 0.0, (double)height, (double)height
    };

    for (int i = 0; i < 4; i++)
    {
        double x1, y1, x2, y2;

        calculateCorner(
            referenceTransform,
            pixelCorners[i],
            lineCorners[i],
            &x1,
            &y1
        );

        calculateCorner(
            currentTransform,
            pixelCorners[i],
            lineCorners[i],
            &x2,
            &y2
        );

        if (!closeEnough(x1, x2) ||
            !closeEnough(y1, y2))
            return 0;
    }

    return 1;
}

int validateDimensions(
    GDALDatasetH dataset,
    const char *path)
{
    int width = GDALGetRasterXSize(dataset);
    int height = GDALGetRasterYSize(dataset);

    if (width != EXPECTED_WIDTH ||
        height != EXPECTED_HEIGHT)
    {
        fprintf(stderr,
                "INVALID: Expected %dx%d: %s "
                "(actual %dx%d)\n",
                EXPECTED_WIDTH,
                EXPECTED_HEIGHT,
                path,
                width,
                height);

        return 0;
    }

    return 1;
}

int validateBandCount(
    GDALDatasetH dataset,
    const char *path)
{
    if (GDALGetRasterCount(dataset) != 1)
    {
        fprintf(stderr,
                "INVALID: Expected one raster band: %s\n",
                path);

        return 0;
    }

    return 1;
}

int validateMetadata(
    GDALDatasetH reference,
    GDALDatasetH current,
    const double referenceTransform[6],
    const char *path,
    int width,
    int height)
{
    double currentTransform[6];

    if (!sameProjection(reference, current))
    {
        fprintf(stderr,
                "INVALID: CRS mismatch: %s\n",
                path);

        return 0;
    }

    if (!readTransform(current, currentTransform))
    {
        fprintf(stderr,
                "INVALID: Missing or invalid geotransform: %s\n",
                path);

        return 0;
    }

    if (!sameTransform(referenceTransform, currentTransform))
    {
        fprintf(stderr,
                "INVALID: Geotransform mismatch: %s\n",
                path);

        return 0;
    }

    if (!sameExtent(
            referenceTransform,
            currentTransform,
            width,
            height))
    {
        fprintf(stderr,
                "INVALID: Geographic extent mismatch: %s\n",
                path);

        return 0;
    }

    return 1;
}

/* RASTER READING */

int readBandPixels(
    GDALDatasetH dataset,
    float *buffer,
    int width,
    int height,
    const char *path)
{
    GDALRasterBandH rasterBand =
        GDALGetRasterBand(dataset, 1);

    if (rasterBand == NULL)
    {
        fprintf(stderr,
                "INVALID: Cannot access raster band: %s\n",
                path);

        return 0;
    }

    CPLErr result = GDALRasterIO(
        rasterBand,
        GF_Read,
        0, 0,
        width, height,
        buffer,
        width, height,
        GDT_Float32,
        0, 0
    );

    if (result != CE_None)
    {
        fprintf(stderr,
                "INVALID: Cannot read pixel data: %s\n",
                path);

        return 0;
    }

    return 1;
}

int getNoDataInformation(
    GDALDatasetH dataset,
    double *noDataValue,
    int *hasNoData,
    const char *path)
{
    GDALRasterBandH rasterBand =
        GDALGetRasterBand(dataset, 1);

    if (rasterBand == NULL)
    {
        fprintf(stderr,
                "INVALID: Cannot access band metadata: %s\n",
                path);

        return 0;
    }

    int success = 0;

    *noDataValue =
        GDALGetRasterNoDataValue(rasterBand, &success);

    *hasNoData = success;

    if (!success)
    {
        printf("NoData metadata not defined: %s\n", path);
    }
    else
    {
        printf("NoData value for %s: ", path);

        if (isnan(*noDataValue))
            printf("NaN\n");
        else
            printf("%.12g\n", *noDataValue);
    }

    return 1;
}

int isValidSample(
    float value,
    double noDataValue,
    int hasNoData)
{
    if (!isfinite(value))
        return 0;

    if (hasNoData)
    {
        if (isnan(noDataValue))
            return 1;

        if (value == (float)noDataValue)
            return 0;
    }

    return 1;
}

/* NDWI AND NDVI */

int calculateIndex(
    float first,
    float second,
    double *result)
{
    if (!isfinite(first) || !isfinite(second))
        return 0;

    double denominator =
        (double)first + (double)second;

    if (!isfinite(denominator) || denominator == 0.0)
        return 0;

    double numerator =
        (double)first - (double)second;

    double value = numerator / denominator;

    if (!isfinite(value) || fabs(value) > FLT_MAX)
        return 0;

    *result = value;

    return 1;
}

/* OTSU'S THRESHOLDING */

int calculateOtsuThreshold(
    float *ndwiData[],
    unsigned char *ndwiValid[],
    int dateCount,
    size_t totalPixels,
    double *threshold)
{
    unsigned long long histogram[OTSU_BINS] = {0};

    unsigned long long totalValid = 0;
    int occupiedBins = 0;

    for (int d = 0; d < dateCount; d++)
    {
        for (size_t i = 0; i < totalPixels; i++)
        {
            if (!ndwiValid[d][i] ||
                !isfinite(ndwiData[d][i]))
                continue;

            double value = ndwiData[d][i];

            if (value < -1.0)
                value = -1.0;

            if (value > 1.0)
                value = 1.0;

            int bin =
                (int)((value + 1.0) * OTSU_BINS / 2.0);

            if (bin >= OTSU_BINS)
                bin = OTSU_BINS - 1;

            histogram[bin]++;
            totalValid++;
        }
    }

    if (totalValid == 0)
    {
        fprintf(stderr,
                "ERROR: No valid NDWI values for Otsu.\n");

        return 0;
    }

    for (int i = 0; i < OTSU_BINS; i++)
    {
        if (histogram[i] > 0)
            occupiedBins++;
    }

    if (occupiedBins < 2)
    {
        fprintf(stderr,
                "ERROR: Insufficient NDWI variation for Otsu.\n");

        return 0;
    }

    double totalSum = 0.0;

    for (int i = 0; i < OTSU_BINS; i++)
        totalSum += (double)i * histogram[i];

    unsigned long long backgroundWeight = 0;
    double backgroundSum = 0.0;

    double maximumVariance = -1.0;
    int bestThreshold = 0;

    for (int t = 0; t < OTSU_BINS - 1; t++)
    {
        backgroundWeight += histogram[t];
        backgroundSum += (double)t * histogram[t];

        if (backgroundWeight == 0)
            continue;

        unsigned long long foregroundWeight =
            totalValid - backgroundWeight;

        if (foregroundWeight == 0)
            break;

        double backgroundMean =
            backgroundSum / backgroundWeight;

        double foregroundMean =
            (totalSum - backgroundSum) / foregroundWeight;

        double difference =
            backgroundMean - foregroundMean;

        double variance =
            (double)backgroundWeight *
            (double)foregroundWeight *
            difference * difference;

        if (variance > maximumVariance)
        {
            maximumVariance = variance;
            bestThreshold = t;
        }
    }

    *threshold =
        -1.0 +
        ((double)(bestThreshold + 1) * 2.0 / OTSU_BINS);

    printf("\nOtsu Histogram Information:\n");
    printf("Histogram bins: %d\n", OTSU_BINS);
    printf("Total valid NDWI values: %llu\n", totalValid);

    return 1;
}

/* K-MEANS CLUSTERING */

double kmeansDistance(
    double ndwi,
    double ndvi,
    const double centroid[2])
{
    double differenceNDWI = ndwi - centroid[0];
    double differenceNDVI = ndvi - centroid[1];

    return sqrt(
        differenceNDWI * differenceNDWI +
        differenceNDVI * differenceNDVI
    );
}

int calculateKMeans(
    float *ndwiData[],
    float *ndviData[],
    unsigned char *ndwiValid[],
    unsigned char *ndviValid[],
    unsigned char *clusterLabels[],
    int dateCount,
    size_t totalPixels,
    double centroids[KMEANS_K][2],
    int *waterCluster)
{
    size_t validCount = 0;
    size_t finalClusterCount[KMEANS_K] = {0};

    for (int d = 0; d < dateCount; d++)
    {
        for (size_t i = 0; i < totalPixels; i++)
        {
            if (ndwiValid[d][i] &&
                ndviValid[d][i] &&
                isfinite(ndwiData[d][i]) &&
                isfinite(ndviData[d][i]))
            {
                validCount++;
            }

            clusterLabels[d][i] = 255;
        }
    }

    if (validCount < KMEANS_K)
    {
        fprintf(stderr,
                "ERROR: Not enough valid pixels for K-Means.\n");

        return 0;
    }

    int firstFound = 0;

    for (int d = 0; d < dateCount && !firstFound; d++)
    {
        for (size_t i = 0; i < totalPixels; i++)
        {
            if (ndwiValid[d][i] &&
                ndviValid[d][i] &&
                isfinite(ndwiData[d][i]) &&
                isfinite(ndviData[d][i]))
            {
                centroids[0][0] = ndwiData[d][i];
                centroids[0][1] = ndviData[d][i];

                firstFound = 1;
                break;
            }
        }
    }

    double maximumDistance = -1.0;

    for (int d = 0; d < dateCount; d++)
    {
        for (size_t i = 0; i < totalPixels; i++)
        {
            if (!ndwiValid[d][i] ||
                !ndviValid[d][i] ||
                !isfinite(ndwiData[d][i]) ||
                !isfinite(ndviData[d][i]))
                continue;

            double distance = kmeansDistance(
                ndwiData[d][i],
                ndviData[d][i],
                centroids[0]
            );

            if (distance > maximumDistance)
            {
                maximumDistance = distance;

                centroids[1][0] = ndwiData[d][i];
                centroids[1][1] = ndviData[d][i];
            }
        }
    }

    printf("\nK-Means Initialization:\n");

    printf("Initial Centroid 1: NDWI=%.6f, NDVI=%.6f\n",
           centroids[0][0], centroids[0][1]);

    printf("Initial Centroid 2: NDWI=%.6f, NDVI=%.6f\n",
           centroids[1][0], centroids[1][1]);

    int completedIterations = 0;

    for (int iter = 0; iter < KMEANS_MAX_ITER; iter++)
    {
        int changed = 0;

        double oldCentroids[KMEANS_K][2];

        for (int c = 0; c < KMEANS_K; c++)
        {
            oldCentroids[c][0] = centroids[c][0];
            oldCentroids[c][1] = centroids[c][1];
        }

        for (int d = 0; d < dateCount; d++)
        {
            for (size_t i = 0; i < totalPixels; i++)
            {
                if (!ndwiValid[d][i] ||
                    !ndviValid[d][i] ||
                    !isfinite(ndwiData[d][i]) ||
                    !isfinite(ndviData[d][i]))
                {
                    clusterLabels[d][i] = 255;
                    continue;
                }

                double distance0 = kmeansDistance(
                    ndwiData[d][i],
                    ndviData[d][i],
                    centroids[0]
                );

                double distance1 = kmeansDistance(
                    ndwiData[d][i],
                    ndviData[d][i],
                    centroids[1]
                );

                unsigned char newCluster =
                    (distance0 <= distance1) ? 0 : 1;

                if (clusterLabels[d][i] != newCluster)
                    changed = 1;

                clusterLabels[d][i] = newCluster;
            }
        }

        double sumNDWI[KMEANS_K] = {0.0};
        double sumNDVI[KMEANS_K] = {0.0};
        size_t clusterCount[KMEANS_K] = {0};

        for (int d = 0; d < dateCount; d++)
        {
            for (size_t i = 0; i < totalPixels; i++)
            {
                unsigned char c = clusterLabels[d][i];

                if (c >= KMEANS_K)
                    continue;

                sumNDWI[c] += ndwiData[d][i];
                sumNDVI[c] += ndviData[d][i];

                clusterCount[c]++;
            }
        }

        double maximumShift = 0.0;

        for (int c = 0; c < KMEANS_K; c++)
        {
            if (clusterCount[c] > 0)
            {
                centroids[c][0] =
                    sumNDWI[c] / clusterCount[c];

                centroids[c][1] =
                    sumNDVI[c] / clusterCount[c];
            }

            double shift = kmeansDistance(
                centroids[c][0],
                centroids[c][1],
                oldCentroids[c]
            );

            if (shift > maximumShift)
                maximumShift = shift;
        }

        completedIterations = iter + 1;

        if (!changed && maximumShift <= KMEANS_TOLERANCE)
            break;
    }

    for (int d = 0; d < dateCount; d++)
    {
        for (size_t i = 0; i < totalPixels; i++)
        {
            if (!ndwiValid[d][i] ||
                !ndviValid[d][i] ||
                !isfinite(ndwiData[d][i]) ||
                !isfinite(ndviData[d][i]))
            {
                clusterLabels[d][i] = 255;
                continue;
            }

            double distance0 = kmeansDistance(
                ndwiData[d][i],
                ndviData[d][i],
                centroids[0]
            );

            double distance1 = kmeansDistance(
                ndwiData[d][i],
                ndviData[d][i],
                centroids[1]
            );

            clusterLabels[d][i] =
                (distance0 <= distance1) ? 0 : 1;

            finalClusterCount[clusterLabels[d][i]]++;
        }
    }

    *waterCluster =
        (centroids[0][0] >= centroids[1][0]) ? 0 : 1;

    printf("\nK-Means Results:\n");
    printf("Number of clusters: %d\n", KMEANS_K);
    printf("Maximum iterations: %d\n", KMEANS_MAX_ITER);
    printf("Completed iterations: %d\n", completedIterations);

    for (int c = 0; c < KMEANS_K; c++)
    {
        printf("\nCluster %d:\n", c + 1);

        printf("Centroid NDWI: %.6f\n", centroids[c][0]);
        printf("Centroid NDVI: %.6f\n", centroids[c][1]);

        printf("Pixel count: %zu\n",
               finalClusterCount[c]);
    }

    printf("\nWater-like cluster: Cluster %d\n",
           *waterCluster + 1);

    return 1;
}

/* OUTPUT DIRECTORY */

int createOutputDirectory(void)
{
    if (mkdir("outputs", 0777) == 0)
        return 1;

    if (errno == EEXIST)
        return 1;

    fprintf(stderr,
            "ERROR: Cannot create outputs directory.\n");

    return 0;
}

/* OTSU WATER MAP */

int createWaterMap(
    GDALDatasetH referenceDataset,
    const float *ndwiData,
    const unsigned char *ndwiValid,
    size_t totalPixels,
    int width,
    int height,
    const char *outputPath,
    double threshold)
{
    GDALDriverH driver = GDALGetDriverByName("GTiff");

    if (driver == NULL)
    {
        fprintf(stderr,
                "ERROR: GeoTIFF driver unavailable.\n");

        return 0;
    }

    unsigned char *waterMap =
        malloc(totalPixels * sizeof(unsigned char));

    if (waterMap == NULL)
    {
        fprintf(stderr,
                "ERROR: Water-map allocation failed.\n");

        return 0;
    }

    size_t waterCount = 0;
    size_t nonWaterCount = 0;
    size_t invalidCount = 0;

    for (size_t i = 0; i < totalPixels; i++)
    {
        if (!ndwiValid[i] || !isfinite(ndwiData[i]))
        {
            waterMap[i] = 255;
            invalidCount++;
        }
        else if (ndwiData[i] > threshold)
        {
            waterMap[i] = 1;
            waterCount++;
        }
        else
        {
            waterMap[i] = 0;
            nonWaterCount++;
        }
    }

    GDALDatasetH outputDataset = GDALCreate(
        driver,
        outputPath,
        width,
        height,
        1,
        GDT_Byte,
        NULL
    );

    if (outputDataset == NULL)
    {
        fprintf(stderr,
                "ERROR: Cannot create water-map output: %s\n",
                outputPath);

        free(waterMap);
        return 0;
    }

    double transform[6];

    if (GDALGetGeoTransform(
            referenceDataset,
            transform) != CE_None ||
        GDALSetGeoTransform(
            outputDataset,
            transform) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot preserve geotransform.\n");

        GDALClose(outputDataset);
        free(waterMap);

        return 0;
    }

    const char *projection =
        GDALGetProjectionRef(referenceDataset);

    if (projection == NULL ||
        projection[0] == '\0' ||
        GDALSetProjection(
            outputDataset,
            projection) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot preserve CRS.\n");

        GDALClose(outputDataset);
        free(waterMap);

        return 0;
    }

    GDALRasterBandH outputBand =
        GDALGetRasterBand(outputDataset, 1);

    GDALSetRasterNoDataValue(outputBand, 255);

    CPLErr result = GDALRasterIO(
        outputBand,
        GF_Write,
        0, 0,
        width, height,
        waterMap,
        width, height,
        GDT_Byte,
        0, 0
    );

    GDALClose(outputDataset);
    free(waterMap);

    if (result != CE_None)
    {
        fprintf(stderr,
                "ERROR: Failed to write water-map pixels.\n");

        return 0;
    }

    printf("\nOtsu water map created: %s\n", outputPath);
    printf("NDWI threshold: %.6f\n", threshold);
    printf("Water pixels: %zu\n", waterCount);
    printf("Non-water pixels: %zu\n", nonWaterCount);
    printf("Invalid pixels: %zu\n", invalidCount);

    return 1;
}

/* K-MEANS MAP */

int createKMeansMap(
    GDALDatasetH referenceDataset,
    const unsigned char *clusterLabels,
    size_t totalPixels,
    int width,
    int height,
    const char *outputPath,
    int waterCluster)
{
    GDALDriverH driver = GDALGetDriverByName("GTiff");

    if (driver == NULL)
    {
        fprintf(stderr,
                "ERROR: GeoTIFF driver unavailable.\n");

        return 0;
    }

    unsigned char *waterMap =
        malloc(totalPixels * sizeof(unsigned char));

    if (waterMap == NULL)
    {
        fprintf(stderr,
                "ERROR: K-Means map allocation failed.\n");

        return 0;
    }

    size_t waterCount = 0;
    size_t nonWaterCount = 0;
    size_t invalidCount = 0;

    for (size_t i = 0; i < totalPixels; i++)
    {
        if (clusterLabels[i] == 255)
        {
            waterMap[i] = 255;
            invalidCount++;
        }
        else if (clusterLabels[i] == waterCluster)
        {
            waterMap[i] = 1;
            waterCount++;
        }
        else
        {
            waterMap[i] = 0;
            nonWaterCount++;
        }
    }

    GDALDatasetH outputDataset = GDALCreate(
        driver,
        outputPath,
        width,
        height,
        1,
        GDT_Byte,
        NULL
    );

    if (outputDataset == NULL)
    {
        fprintf(stderr,
                "ERROR: Cannot create K-Means output: %s\n",
                outputPath);

        free(waterMap);
        return 0;
    }

    double transform[6];

    if (GDALGetGeoTransform(
            referenceDataset,
            transform) != CE_None ||
        GDALSetGeoTransform(
            outputDataset,
            transform) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot preserve K-Means geotransform.\n");

        GDALClose(outputDataset);
        free(waterMap);

        return 0;
    }

    const char *projection =
        GDALGetProjectionRef(referenceDataset);

    if (projection == NULL ||
        projection[0] == '\0' ||
        GDALSetProjection(
            outputDataset,
            projection) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot preserve K-Means CRS.\n");

        GDALClose(outputDataset);
        free(waterMap);

        return 0;
    }

    GDALRasterBandH outputBand =
        GDALGetRasterBand(outputDataset, 1);

    GDALSetRasterNoDataValue(outputBand, 255);

    CPLErr result = GDALRasterIO(
        outputBand,
        GF_Write,
        0, 0,
        width, height,
        waterMap,
        width, height,
        GDT_Byte,
        0, 0
    );

    GDALClose(outputDataset);
    free(waterMap);

    if (result != CE_None)
    {
        fprintf(stderr,
                "ERROR: Failed to write K-Means map.\n");

        return 0;
    }

    printf("\nK-Means map created: %s\n", outputPath);
    printf("Water-like pixels: %zu\n", waterCount);
    printf("Other pixels: %zu\n", nonWaterCount);
    printf("Invalid pixels: %zu\n", invalidCount);

    return 1;
}

/* MORPHOLOGICAL OPERATIONS */

void morphologicalPass(
    const unsigned char *input,
    unsigned char *output,
    int width,
    int height,
    int erosion)
{
    for (int y = 0; y < height; y++)
    {
        for (int x = 0; x < width; x++)
        {
            size_t index = (size_t)y * width + x;

            if (input[index] == 255)
            {
                output[index] = 255;
                continue;
            }

            int foundValid = 0;
            int result = erosion ? 1 : 0;

            for (int dy = -1; dy <= 1; dy++)
            {
                for (int dx = -1; dx <= 1; dx++)
                {
                    int nx = x + dx;
                    int ny = y + dy;

                    if (nx < 0 || nx >= width ||
                        ny < 0 || ny >= height)
                        continue;

                    unsigned char neighbor =
                        input[(size_t)ny * width + nx];

                    if (neighbor == 255)
                        continue;

                    foundValid = 1;

                    if (erosion && neighbor == 0)
                        result = 0;

                    if (!erosion && neighbor == 1)
                        result = 1;
                }
            }

            output[index] =
                foundValid ? (unsigned char)result : input[index];
        }
    }
}

int createMorphologicalMap(
    const char *inputPath,
    const char *outputPath,
    size_t totalPixels,
    int width,
    int height)
{
    GDALDatasetH inputDataset =
        GDALOpen(inputPath, GA_ReadOnly);

    if (inputDataset == NULL)
    {
        fprintf(stderr,
                "ERROR: Cannot open water map for morphology: %s\n",
                inputPath);

        return 0;
    }

    unsigned char *original = malloc(totalPixels);
    unsigned char *stage1 = malloc(totalPixels);
    unsigned char *stage2 = malloc(totalPixels);
    unsigned char *stage3 = malloc(totalPixels);
    unsigned char *finalMap = malloc(totalPixels);

    if (original == NULL || stage1 == NULL ||
        stage2 == NULL || stage3 == NULL ||
        finalMap == NULL)
    {
        fprintf(stderr,
                "ERROR: Morphological-operation memory allocation failed.\n");

        free(original);
        free(stage1);
        free(stage2);
        free(stage3);
        free(finalMap);

        GDALClose(inputDataset);
        return 0;
    }

    GDALRasterBandH inputBand =
        GDALGetRasterBand(inputDataset, 1);

    if (inputBand == NULL ||
        GDALRasterIO(
            inputBand,
            GF_Read,
            0, 0,
            width, height,
            original,
            width, height,
            GDT_Byte,
            0, 0) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot read water-map pixels for morphology.\n");

        free(original);
        free(stage1);
        free(stage2);
        free(stage3);
        free(finalMap);

        GDALClose(inputDataset);
        return 0;
    }

    morphologicalPass(original, stage1, width, height, 1);
    morphologicalPass(stage1, stage2, width, height, 0);

    morphologicalPass(stage2, stage3, width, height, 0);
    morphologicalPass(stage3, finalMap, width, height, 1);

    GDALDriverH driver = GDALGetDriverByName("GTiff");
    GDALDatasetH outputDataset = NULL;

    if (driver != NULL)
    {
        outputDataset = GDALCreate(
            driver,
            outputPath,
            width,
            height,
            1,
            GDT_Byte,
            NULL
        );
    }

    if (outputDataset == NULL)
    {
        fprintf(stderr,
                "ERROR: Cannot create morphological output: %s\n",
                outputPath);

        free(original);
        free(stage1);
        free(stage2);
        free(stage3);
        free(finalMap);

        GDALClose(inputDataset);
        return 0;
    }

    double transform[6];
    const char *projection =
        GDALGetProjectionRef(inputDataset);

    if (GDALGetGeoTransform(
            inputDataset, transform) != CE_None ||
        GDALSetGeoTransform(
            outputDataset, transform) != CE_None ||
        projection == NULL ||
        projection[0] == '\0' ||
        GDALSetProjection(
            outputDataset, projection) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot preserve georeferencing for morphological map.\n");

        GDALClose(outputDataset);
        GDALClose(inputDataset);

        free(original);
        free(stage1);
        free(stage2);
        free(stage3);
        free(finalMap);

        return 0;
    }

    GDALRasterBandH outputBand =
        GDALGetRasterBand(outputDataset, 1);

    GDALSetRasterNoDataValue(outputBand, 255);

    CPLErr writeResult = GDALRasterIO(
        outputBand,
        GF_Write,
        0, 0,
        width, height,
        finalMap,
        width, height,
        GDT_Byte,
        0, 0
    );

    GDALClose(outputDataset);
    GDALClose(inputDataset);

    free(original);
    free(stage1);
    free(stage2);
    free(stage3);
    free(finalMap);

    if (writeResult != CE_None)
    {
        fprintf(stderr,
                "ERROR: Failed to write morphological map: %s\n",
                outputPath);

        return 0;
    }

    printf("Morphological map created: %s\n", outputPath);
    printf("Operations applied: Opening (erosion + dilation), then Closing (dilation + erosion).\n");

    return 1;
}

/* PRINT SAMPLE FINAL FLOOD WATER MAP */

void printSampleFinalFloodMap(
    const unsigned char *finalMap,
    int width,
    int height)
{
    int sampleWidth =
        (width < SAMPLE_WIDTH) ? width : SAMPLE_WIDTH;

    int sampleHeight =
        (height < SAMPLE_HEIGHT) ? height : SAMPLE_HEIGHT;

    printf("\n\n");
    printf("============================================================\n");
    printf("              SAMPLE FINAL FLOOD WATER MAP\n");
    printf("============================================================\n");

    printf("\nFull map dimensions: %d x %d pixels\n",
           width, height);

    printf("Sample dimensions: %d x %d pixels\n",
           sampleWidth, sampleHeight);

    printf("\nLEGEND:\n");
    printf("  0   = No new water detected\n");
    printf("  1   = Both Otsu and K-Means detect new water\n");
    printf("  2   = Only one method detects new water\n");
    printf("  255 = NoData / Invalid pixel\n");

    printf("\nSAMPLE PIXEL MATRIX:\n\n");

    printf("      ");

    for (int x = 0; x < sampleWidth; x++)
        printf("%3d ", x);

    printf("\n");

    printf("      ");

    for (int x = 0; x < sampleWidth; x++)
        printf("----");

    printf("\n");

    for (int y = 0; y < sampleHeight; y++)
    {
        printf("%3d | ", y);

        for (int x = 0; x < sampleWidth; x++)
        {
            unsigned char value =
                finalMap[(size_t)y * width + x];

            printf("%3u ", (unsigned int)value);
        }

        printf("\n");
    }

    printf("\n============================================================\n");
    printf("             END OF SAMPLE FLOOD WATER MAP\n");
    printf("============================================================\n");
}

/* FINAL FLOOD WATER MAP */

int createFinalFloodMap(
    const char *otsuPrePath,
    const char *otsuPostPath,
    const char *kmeansPrePath,
    const char *kmeansPostPath,
    const char *outputPath)
{
    GDALDatasetH input[4] = {NULL};
    unsigned char *maps[4] = {NULL};
    unsigned char *finalMap = NULL;
    GDALDatasetH outputDataset = NULL;

    int success = 0;

    const char *paths[4] =
    {
        otsuPrePath,
        otsuPostPath,
        kmeansPrePath,
        kmeansPostPath
    };

    int width = 0;
    int height = 0;
    size_t totalPixels = 0;

    double referenceTransform[6];

    size_t confirmedCount = 0;
    size_t uncertainCount = 0;
    size_t noFloodCount = 0;
    size_t noDataCount = 0;

    for (int i = 0; i < 4; i++)
    {
        input[i] = GDALOpen(paths[i], GA_ReadOnly);

        if (input[i] == NULL)
        {
            fprintf(stderr,
                    "ERROR: Cannot open input map: %s\n",
                    paths[i]);

            goto final_cleanup;
        }

        if (GDALGetRasterCount(input[i]) != 1)
        {
            fprintf(stderr,
                    "ERROR: Expected one raster band: %s\n",
                    paths[i]);

            goto final_cleanup;
        }
    }

    width = GDALGetRasterXSize(input[0]);
    height = GDALGetRasterYSize(input[0]);

    if (width <= 0 || height <= 0 ||
        (size_t)width > SIZE_MAX / (size_t)height)
    {
        fprintf(stderr,
                "ERROR: Invalid final-map dimensions.\n");

        goto final_cleanup;
    }

    totalPixels = (size_t)width * (size_t)height;

    if (!readTransform(input[0], referenceTransform))
    {
        fprintf(stderr,
                "ERROR: Invalid reference geotransform for final map.\n");

        goto final_cleanup;
    }

    for (int i = 1; i < 4; i++)
    {
        double currentTransform[6];

        if (GDALGetRasterXSize(input[i]) != width ||
            GDALGetRasterYSize(input[i]) != height)
        {
            fprintf(stderr,
                    "ERROR: Input map dimensions do not match: %s\n",
                    paths[i]);

            goto final_cleanup;
        }

        if (!sameProjection(input[0], input[i]))
        {
            fprintf(stderr,
                    "ERROR: CRS mismatch in final-map input: %s\n",
                    paths[i]);

            goto final_cleanup;
        }

        if (!readTransform(input[i], currentTransform) ||
            !sameTransform(referenceTransform, currentTransform) ||
            !sameExtent(
                referenceTransform,
                currentTransform,
                width,
                height))
        {
            fprintf(stderr,
                    "ERROR: Georeferencing mismatch in final-map input: %s\n",
                    paths[i]);

            goto final_cleanup;
        }
    }

    for (int i = 0; i < 4; i++)
    {
        maps[i] = malloc(totalPixels);

        if (maps[i] == NULL)
        {
            fprintf(stderr,
                    "ERROR: Final-map input memory allocation failed.\n");

            goto final_cleanup;
        }

        GDALRasterBandH band =
            GDALGetRasterBand(input[i], 1);

        if (band == NULL ||
            GDALRasterIO(
                band,
                GF_Read,
                0, 0,
                width, height,
                maps[i],
                width, height,
                GDT_Byte,
                0, 0) != CE_None)
        {
            fprintf(stderr,
                    "ERROR: Cannot read final-map input: %s\n",
                    paths[i]);

            goto final_cleanup;
        }
    }

    finalMap = malloc(totalPixels);

    if (finalMap == NULL)
    {
        fprintf(stderr,
                "ERROR: Final-map memory allocation failed.\n");

        goto final_cleanup;
    }

    for (size_t i = 0; i < totalPixels; i++)
    {
        unsigned char otsuPre = maps[0][i];
        unsigned char otsuPost = maps[1][i];
        unsigned char kmeansPre = maps[2][i];
        unsigned char kmeansPost = maps[3][i];

        if (otsuPre > 1 || otsuPost > 1 ||
            kmeansPre > 1 || kmeansPost > 1)
        {
            finalMap[i] = 255;
            noDataCount++;
            continue;
        }

        int otsuFlood =
            (otsuPre == 0 && otsuPost == 1);

        int kmeansFlood =
            (kmeansPre == 0 && kmeansPost == 1);

        if (otsuFlood && kmeansFlood)
        {
            finalMap[i] = 1;
            confirmedCount++;
        }
        else if (otsuFlood || kmeansFlood)
        {
            finalMap[i] = 2;
            uncertainCount++;
        }
        else
        {
            finalMap[i] = 0;
            noFloodCount++;
        }
    }

    GDALDriverH driver =
        GDALGetDriverByName("GTiff");

    if (driver == NULL)
    {
        fprintf(stderr,
                "ERROR: GeoTIFF driver unavailable for final map.\n");

        goto final_cleanup;
    }

    outputDataset = GDALCreate(
        driver,
        outputPath,
        width,
        height,
        1,
        GDT_Byte,
        NULL
    );

    if (outputDataset == NULL)
    {
        fprintf(stderr,
                "ERROR: Cannot create final flood map: %s\n",
                outputPath);

        goto final_cleanup;
    }

    if (GDALSetGeoTransform(
            outputDataset,
            referenceTransform) != CE_None ||
        GDALSetProjection(
            outputDataset,
            GDALGetProjectionRef(input[0])) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Cannot preserve final-map georeferencing.\n");

        goto final_cleanup;
    }

    GDALRasterBandH outputBand =
        GDALGetRasterBand(outputDataset, 1);

    if (outputBand == NULL)
    {
        fprintf(stderr,
                "ERROR: Cannot access final-map output band.\n");

        goto final_cleanup;
    }

    GDALSetRasterNoDataValue(outputBand, 255);

    if (GDALRasterIO(
            outputBand,
            GF_Write,
            0, 0,
            width, height,
            finalMap,
            width, height,
            GDT_Byte,
            0, 0) != CE_None)
    {
        fprintf(stderr,
                "ERROR: Failed to write final flood map.\n");

        goto final_cleanup;
    }

    success = 1;

    printf("\n====================================\n");
    printf("FINAL FLOOD WATER MAP CREATED\n");
    printf("====================================\n");

    printf("Output: %s\n", outputPath);

    printf("\nPixel classification:\n");
    printf("0 = No new water detected\n");
    printf("1 = Both Otsu and K-Means detect new water\n");
    printf("2 = Only one method detects new water\n");
    printf("255 = NoData\n");

    printf("\nFinal map statistics:\n");

    printf("Confirmed flood candidate pixels: %zu\n",
           confirmedCount);

    printf("Uncertain flood candidate pixels: %zu\n",
           uncertainCount);

    printf("No new water pixels: %zu\n",
           noFloodCount);

    printf("NoData pixels: %zu\n",
           noDataCount);

    double pixelArea =
        fabs(referenceTransform[1] * referenceTransform[5] -
             referenceTransform[2] * referenceTransform[4]);

    printf("\nPixel area from geotransform: %.4f square map units\n",
           pixelArea);

    if (pixelArea > 0.0)
    {
        printf("Confirmed candidate area: %.4f square map units\n",
               confirmedCount * pixelArea);

        printf("Uncertain candidate area: %.4f square map units\n",
               uncertainCount * pixelArea);
    }

    /* PRINT SAMPLE FROM THE ACTUAL FINAL MAP */

    printSampleFinalFloodMap(
        finalMap,
        width,
        height
    );

final_cleanup:

    if (outputDataset != NULL)
        GDALClose(outputDataset);

    for (int i = 0; i < 4; i++)
    {
        free(maps[i]);

        if (input[i] != NULL)
            GDALClose(input[i]);
    }

    free(finalMap);

    return success;
}


/* ============================================================
DISJOINT SET UNION (DSU)
Path Compression + Union by Size
8-Connectivity
============================================================ */

#define DSU_NODATA UINT32_MAX

size_t findRoot(size_t *parent, size_t node)
{
if (parent[node] != node)
parent[node] = findRoot(parent, parent[node]);

return parent[node];
}

void unionSets(
size_t *parent,
size_t *componentSize,
size_t a,
size_t b)
{
size_t rootA = findRoot(parent, a);
size_t rootB = findRoot(parent, b);

if (rootA == rootB)
return;

if (componentSize[rootA] < componentSize[rootB])
{
size_t temp = rootA;
rootA = rootB;
rootB = temp;
}

parent[rootB] = rootA;
componentSize[rootA] += componentSize[rootB];
}

int createDSURegions(
const char *finalMapPath,
const char *regionMapPath,
const char *csvPath,
const char *summaryPath)
{
GDALDatasetH input = NULL;
GDALDatasetH output = NULL;

unsigned char *map = NULL;
size_t *parent = NULL;
size_t *componentSize = NULL;

uint32_t *regionMap = NULL;
uint32_t *rootToRegion = NULL;

size_t *regionCounts = NULL;

FILE *csv = NULL;
FILE *summary = NULL;

int success = 0;

input = GDALOpen(finalMapPath, GA_ReadOnly);

if (input == NULL)
{
fprintf(stderr, "DSU ERROR: Cannot open final map.\n");
goto cleanup;
}

int width = GDALGetRasterXSize(input);
int height = GDALGetRasterYSize(input);

if (width <= 0 || height <= 0 ||
(size_t)width > SIZE_MAX / (size_t)height)
{
fprintf(stderr, "DSU ERROR: Invalid raster dimensions.\n");
goto cleanup;
}

size_t totalPixels = (size_t)width * (size_t)height;

if (totalPixels >= UINT32_MAX ||
totalPixels > SIZE_MAX / sizeof(size_t) ||
totalPixels > SIZE_MAX / sizeof(uint32_t))
{
fprintf(stderr, "DSU ERROR: Raster is too large.\n");
goto cleanup;
}

double transform[6];

if (!readTransform(input, transform))
{
fprintf(stderr, "DSU ERROR: Invalid geotransform.\n");
goto cleanup;
}

GDALRasterBandH inputBand = GDALGetRasterBand(input, 1);

if (inputBand == NULL)
{
fprintf(stderr, "DSU ERROR: Cannot access input band.\n");
goto cleanup;
}

map = malloc(totalPixels);
parent = malloc(totalPixels * sizeof(size_t));
componentSize = calloc(totalPixels, sizeof(size_t));

regionMap = malloc(totalPixels * sizeof(uint32_t));
rootToRegion = calloc(totalPixels, sizeof(uint32_t));

regionCounts = calloc(totalPixels, sizeof(size_t));

if (!map || !parent || !componentSize ||
!regionMap || !rootToRegion || !regionCounts)
{
fprintf(stderr, "DSU ERROR: Memory allocation failed.\n");
goto cleanup;
}

if (GDALRasterIO(
inputBand, GF_Read,
0, 0, width, height,
map, width, height,
GDT_Byte, 0, 0) != CE_None)
{
fprintf(stderr, "DSU ERROR: Cannot read final map.\n");
goto cleanup;
}

size_t candidatePixels = 0;
size_t noDataPixels = 0;

/*
1 = Confirmed water candidate
2 = Water candidate detected by one method

BOTH values are treated as flood pixels.

0 = Background
255 = NoData
*/

for (size_t i = 0; i < totalPixels; i++)
{
if (map[i] == 1 || map[i] == 2)
{
parent[i] = i;
componentSize[i] = 1;

candidatePixels++;
regionMap[i] = 0;
}
else if (map[i] == 0)
{
parent[i] = SIZE_MAX;
regionMap[i] = 0;
}
else if (map[i] == 255)
{
parent[i] = SIZE_MAX;
regionMap[i] = DSU_NODATA;
noDataPixels++;
}
else
{
fprintf(stderr,
"DSU ERROR: Unexpected pixel value %u.\n",
(unsigned int)map[i]);

goto cleanup;
}
}

/*
8-connectivity:
Left, Upper-left, Up, Upper-right.
*/

for (int y = 0; y < height; y++)
{
for (int x = 0; x < width; x++)
{
size_t current = (size_t)y * width + x;

if (map[current] != 1 && map[current] != 2)
continue;

if (x > 0 &&
(map[current - 1] == 1 ||
map[current - 1] == 2))
{
unionSets(parent, componentSize,
current, current - 1);
}

if (y > 0 && x > 0)
{
size_t upperLeft = current - width - 1;

if (map[upperLeft] == 1 || map[upperLeft] == 2)
{
unionSets(parent, componentSize,
current, upperLeft);
}
}

if (y > 0)
{
size_t upper = current - width;

if (map[upper] == 1 || map[upper] == 2)
{
unionSets(parent, componentSize,
current, upper);
}
}

if (y > 0 && x < width - 1)
{
size_t upperRight = current - width + 1;

if (map[upperRight] == 1 ||
map[upperRight] == 2)
{
unionSets(parent, componentSize,
current, upperRight);
}
}
}
}

/*
Assign region IDs in row-major order.
*/

uint32_t regionCount = 0;

for (size_t i = 0; i < totalPixels; i++)
{
if (map[i] != 1 && map[i] != 2)
continue;

size_t root = findRoot(parent, i);

if (rootToRegion[root] == 0)
{
if (regionCount == UINT32_MAX - 1)
{
fprintf(stderr,
"DSU ERROR: Too many connected regions.\n");
goto cleanup;
}

regionCount++;
rootToRegion[root] = regionCount;
}

uint32_t id = rootToRegion[root];

regionMap[i] = id;
regionCounts[id]++;
}

GDALDriverH driver = GDALGetDriverByName("GTiff");

if (driver == NULL)
{
fprintf(stderr, "DSU ERROR: GeoTIFF driver unavailable.\n");
goto cleanup;
}

output = GDALCreate(
driver,
regionMapPath,
width,
height,
1,
GDT_UInt32,
NULL
);

if (output == NULL)
{
fprintf(stderr, "DSU ERROR: Cannot create region map.\n");
goto cleanup;
}

if (GDALSetGeoTransform(output, transform) != CE_None ||
GDALSetProjection(
output, GDALGetProjectionRef(input)) != CE_None)
{
fprintf(stderr, "DSU ERROR: Cannot preserve georeferencing.\n");
goto cleanup;
}

GDALRasterBandH outputBand = GDALGetRasterBand(output, 1);

if (outputBand == NULL)
{
fprintf(stderr, "DSU ERROR: Cannot access output band.\n");
goto cleanup;
}

if (GDALSetRasterNoDataValue(
outputBand, (double)DSU_NODATA) != CE_None)
{
fprintf(stderr, "DSU ERROR: Cannot set NoData value.\n");
goto cleanup;
}

if (GDALRasterIO(
outputBand, GF_Write,
0, 0, width, height,
regionMap, width, height,
GDT_UInt32, 0, 0) != CE_None)
{
fprintf(stderr, "DSU ERROR: Cannot write region map.\n");
goto cleanup;
}

double pixelArea = fabs(
transform[1] * transform[5] -
transform[2] * transform[4]
);

size_t largestRegion = 0;
uint32_t largestRegionID = 0;

/* CSV REPORT */

csv = fopen(csvPath, "w");

if (csv == NULL)
{
fprintf(stderr, "DSU ERROR: Cannot create CSV.\n");
goto cleanup;
}

fprintf(csv,
"Region ID,Pixel Count,Agreement Pixels,"
"Area (Square Units)\n");

for (uint32_t id = 1; id <= regionCount; id++)
{
double area = regionCounts[id] * pixelArea;

fprintf(csv, "%u,%zu,%zu,%.4f\n",
id,
regionCounts[id],
regionCounts[id],
area);

if (regionCounts[id] > largestRegion)
{
largestRegion = regionCounts[id];
largestRegionID = id;
}
}

if (fclose(csv) != 0)
{
csv = NULL;
fprintf(stderr, "DSU ERROR: Cannot finish CSV.\n");
goto cleanup;
}

csv = NULL;

/* FORMATTED SUMMARY REPORT */

summary = fopen(summaryPath, "w");

if (summary == NULL)
{
fprintf(stderr, "DSU ERROR: Cannot create summary.\n");
goto cleanup;
}

fprintf(summary,
"============================================================\n");
fprintf(summary,
" FLOOD REGION ANALYSIS\n");
fprintf(summary,
"============================================================\n\n");

fprintf(summary, "Algorithm Information\n");
fprintf(summary,
"------------------------------------------------------------\n");
fprintf(summary, "Algorithm : Disjoint Set Union\n");
fprintf(summary, "Connectivity : 8-Connected\n");
fprintf(summary, "Path Compression : Enabled\n");
fprintf(summary, "Union by Size : Enabled\n");
fprintf(summary, "Image Dimensions : %d x %d\n\n",
width, height);

fprintf(summary, "Flood Detection Results\n");
fprintf(summary,
"------------------------------------------------------------\n");
fprintf(summary, "Total Flood Regions : %u\n", regionCount);
fprintf(summary, "Total Flood Pixels : %zu\n", candidatePixels);
fprintf(summary, "Total NoData Pixels : %zu\n", noDataPixels);
fprintf(summary, "Pixel Area : %.4f square units\n",
pixelArea);
fprintf(summary, "Total Flood Area : %.4f square units\n\n",
candidatePixels * pixelArea);

fprintf(summary, "Largest Connected Region\n");
fprintf(summary,
"------------------------------------------------------------\n");
fprintf(summary, "Region ID : %u\n", largestRegionID);
fprintf(summary, "Pixel Count : %zu\n\n", largestRegion);

fprintf(summary, "Individual Region Statistics\n");
fprintf(summary,
"============================================================\n");

fprintf(summary,
"%-12s %-16s %-20s %-16s\n",
"Region ID",
"Pixel Count",
"Agreement Pixels",
"Area (Sq. Units)");

fprintf(summary,
"------------------------------------------------------------\n");

for (uint32_t id = 1; id <= regionCount; id++)
{
fprintf(summary,
"%-12u %-16zu %-20zu %-16.4f\n",
id,
regionCounts[id],
regionCounts[id],
regionCounts[id] * pixelArea);
}

fprintf(summary,
"============================================================\n");

if (fclose(summary) != 0)
{
summary = NULL;
fprintf(stderr, "DSU ERROR: Cannot finish summary.\n");
goto cleanup;
}

summary = NULL;

/* CONCISE DSU TERMINAL SUMMARY */
printf("\n==============================================\n");
printf("DISJOINT SET UNION (DSU) SUMMARY\n");
printf("==============================================\n");
printf("DSU grouped connected flood-candidate pixels into regions using 8-connectivity.\n");
printf("Path compression and union-by-size were used to make grouping efficient.\n");
printf("Both confirmed (1) and uncertain (2) candidate pixels were included.\n");
printf("Total connected flood regions : %u\n", regionCount);
printf("Total flood-candidate pixels  : %zu\n", candidatePixels);
printf("Total NoData pixels           : %zu\n", noDataPixels);
printf("Total flood area              : %.4f square units\n", candidatePixels * pixelArea);
printf("Region map saved              : %s\n", regionMapPath);
printf("Region statistics saved       : %s\n", csvPath);
printf("DSU summary saved             : %s\n", summaryPath);

printf("\nDSU Sample Regions (first two region IDs):\n");
printf("%-12s %-16s %-20s %-18s\n",
       "Region ID", "Pixel Count", "Agreement Pixels", "Area (Sq. Units)");
for (uint32_t id = 1; id <= regionCount && id <= 2; id++)
{
    printf("%-12u %-16zu %-20zu %-18.4f\n",
           id, regionCounts[id], regionCounts[id], regionCounts[id] * pixelArea);
}

success = 1;

cleanup:

if (csv != NULL)
fclose(csv);

if (summary != NULL)
fclose(summary);

if (output != NULL)
GDALClose(output);

if (input != NULL)
GDALClose(input);

free(map);
free(parent);
free(componentSize);
free(regionMap);
free(rootToRegion);
free(regionCounts);

return success;
}
/* PRIORITY QUEUE FOR FLOOD REGION PRIORITIZATION */

typedef struct
{
    unsigned int regionID;
    size_t pixelCount;
    size_t agreementPixels;
    double area;
} RegionPriority;

int higherPriority(RegionPriority a, RegionPriority b)
{
    if (a.pixelCount != b.pixelCount)
        return a.pixelCount > b.pixelCount;

    if (a.area != b.area)
        return a.area > b.area;

    return a.regionID < b.regionID;
}

void heapPush(RegionPriority heap[], size_t *heapSize, RegionPriority value)
{
    size_t i = (*heapSize)++;
    heap[i] = value;

    while (i > 0)
    {
        size_t parent = (i - 1) / 2;

        if (!higherPriority(heap[i], heap[parent]))
            break;

        RegionPriority temp = heap[i];
        heap[i] = heap[parent];
        heap[parent] = temp;
        i = parent;
    }
}

RegionPriority heapPop(RegionPriority heap[], size_t *heapSize)
{
    RegionPriority result = heap[0];
    heap[0] = heap[--(*heapSize)];

    size_t i = 0;

    while (1)
    {
        size_t left = 2 * i + 1;
        size_t right = 2 * i + 2;
        size_t best = i;

        if (left < *heapSize && higherPriority(heap[left], heap[best]))
            best = left;

        if (right < *heapSize && higherPriority(heap[right], heap[best]))
            best = right;

        if (best == i)
            break;

        RegionPriority temp = heap[i];
        heap[i] = heap[best];
        heap[best] = temp;
        i = best;
    }

    return result;
}

int createPriorityQueueReport(
    const char *statisticsPath,
    const char *priorityPath)
{
    FILE *input = fopen(statisticsPath, "r");
    FILE *output = NULL;
    RegionPriority *heap = NULL;
    size_t heapSize = 0;
    size_t capacity = 0;
    char line[512];

    if (input == NULL)
    {
        fprintf(stderr, "PRIORITY QUEUE ERROR: Cannot open region statistics.\n");
        return 0;
    }

    /* Skip CSV header. */
    if (fgets(line, sizeof(line), input) == NULL)
    {
        fclose(input);
        fprintf(stderr, "PRIORITY QUEUE ERROR: Statistics file is empty.\n");
        return 0;
    }

    while (fgets(line, sizeof(line), input) != NULL)
    {
        RegionPriority region;

        if (sscanf(line, "%u,%zu,%zu,%lf",
                   &region.regionID,
                   &region.pixelCount,
                   &region.agreementPixels,
                   &region.area) != 4)
        {
            free(heap);
            fclose(input);
            fprintf(stderr, "PRIORITY QUEUE ERROR: Invalid CSV record.\n");
            return 0;
        }

        if (heapSize == capacity)
        {
            size_t newCapacity = (capacity == 0) ? 16 : capacity * 2;
            RegionPriority *newHeap = realloc(heap, newCapacity * sizeof(RegionPriority));

            if (newHeap == NULL)
            {
                free(heap);
                fclose(input);
                fprintf(stderr, "PRIORITY QUEUE ERROR: Memory allocation failed.\n");
                return 0;
            }

            heap = newHeap;
            capacity = newCapacity;
        }

        heapPush(heap, &heapSize, region);
    }

    fclose(input);

    output = fopen(priorityPath, "w");

    if (output == NULL)
    {
        free(heap);
        fprintf(stderr, "PRIORITY QUEUE ERROR: Cannot create priority report.\n");
        return 0;
    }

    fprintf(output, "FLOOD REGION PRIORITY REPORT\n\n");
    fprintf(output, "Priority is based on flooded pixel count and area (highest first).\n\n");
    fprintf(output, "%-12s %-12s %-16s %-20s %-18s\n",
            "Priority No.", "Region ID", "Pixel Count", "Agreement Pixels", "Area (Sq. Units)");
    fprintf(output, "-----------------------------------------------------------------------------------\n");

    RegionPriority largest = {0, 0, 0, 0.0};
    RegionPriority samples[3];
    size_t sampleCount = 0;
    int hasLargest = 0;

    size_t priorityNumber = 0;
    while (heapSize > 0)
    {
        RegionPriority current = heapPop(heap, &heapSize);
        priorityNumber++;

        if (!hasLargest)
        {
            largest = current;
            hasLargest = 1;
        }

        if (sampleCount < 3)
            samples[sampleCount++] = current;

        fprintf(output, "%-12zu %-12u %-16zu %-20zu %-18.2f\n",
                priorityNumber,
                current.regionID,
                current.pixelCount,
                current.agreementPixels,
                current.area);
    }

    fclose(output);

    printf("\nFlood Region Priority Analysis\n");

    if (hasLargest)
    {
        printf("Largest Flooded Region : Region %u (%zu pixels, %.2f sq. units)\n",
               largest.regionID, largest.pixelCount, largest.area);

        printf("Top %zu Priority Regions (sample):\n", sampleCount);
        printf("%-12s %-12s %-14s %-18s %-16s\n",
               "Priority No.", "Region ID", "Pixel Count", "Agreement Pixels", "Area");

        for (size_t i = 0; i < sampleCount; i++)
        {
            printf("%-12zu %-12u %-14zu %-18zu %-16.2f\n",
                   i + 1,
                   samples[i].regionID,
                   samples[i].pixelCount,
                   samples[i].agreementPixels,
                   samples[i].area);
        }
    }
    else
    {
        printf("No connected flooded regions found.\n");
    }

    printf("Priority report created: %s\n", priorityPath);

    free(heap);
    return 1;
}

/* MAIN FUNCTION */

int main(void)
{
    GDALAllRegister();

    GDALDatasetH datasets[DATE_COUNT][BAND_COUNT] = {{NULL}};

    float *bandData[DATE_COUNT][BAND_COUNT] = {{NULL}};

    unsigned char *bandValid[DATE_COUNT][BAND_COUNT] = {{NULL}};

    double noDataValues[DATE_COUNT][BAND_COUNT] = {{0}};
    int hasNoData[DATE_COUNT][BAND_COUNT] = {{0}};

    float *ndwiData[DATE_COUNT] = {NULL};
    float *ndviData[DATE_COUNT] = {NULL};

    unsigned char *ndwiValid[DATE_COUNT] = {NULL};
    unsigned char *ndviValid[DATE_COUNT] = {NULL};

    unsigned char *kmeansLabels[DATE_COUNT] = {NULL};

    double centroids[KMEANS_K][2] = {{0}};
    int waterCluster = 0;

    int width = 0;
    int height = 0;

    size_t totalPixels = 0;
    size_t totalStoredValues = 0;

    double referenceTransform[6] = {0};
    double otsuThreshold = 0.0;

    int status = EXIT_FAILURE;

    printf("Starting input validation...\n\n");

    /* Open all TIFF files. */

    for (int d = 0; d < DATE_COUNT; d++)
    {
        for (int b = 0; b < BAND_COUNT; b++)
        {
            const char *path = filePaths[d][b];

            datasets[d][b] = GDALOpen(path, GA_ReadOnly);

            if (datasets[d][b] == NULL)
            {
                fprintf(stderr,
                        "INVALID: Cannot open file: %s\n",
                        path);

                goto cleanup;
            }

            if (!validateDimensions(datasets[d][b], path))
                goto cleanup;

            if (!validateBandCount(datasets[d][b], path))
                goto cleanup;
        }
    }

    width = GDALGetRasterXSize(datasets[0][0]);
    height = GDALGetRasterYSize(datasets[0][0]);

    if (!readTransform(datasets[0][0], referenceTransform))
    {
        fprintf(stderr,
                "INVALID: Reference geotransform is missing or invalid.\n");

        goto cleanup;
    }

    const char *referenceProjection =
        GDALGetProjectionRef(datasets[0][0]);

    if (referenceProjection == NULL ||
        referenceProjection[0] == '\0')
    {
        fprintf(stderr,
                "INVALID: Reference CRS is missing.\n");

        goto cleanup;
    }

    for (int d = 0; d < DATE_COUNT; d++)
    {
        for (int b = 0; b < BAND_COUNT; b++)
        {
            if (d == 0 && b == 0)
                continue;

            if (!validateMetadata(
                    datasets[0][0],
                    datasets[d][b],
                    referenceTransform,
                    filePaths[d][b],
                    width,
                    height))
            {
                goto cleanup;
            }
        }
    }

    printf("\n====================================\n");
    printf("INPUT VALIDATION SUCCESSFUL!\n");
    printf("====================================\n");

    printf("All 8 TIFF files opened successfully.\n");
    printf("Raster band count validation passed.\n");
    printf("Image dimensions: %d x %d\n", width, height);
    printf("Georeferencing information validated.\n");
    printf("Grid alignment validation passed.\n");
    printf("Coordinate Reference System validation passed.\n");

    printf("\nAll input images are valid for comparison.\n");

    if ((size_t)width > SIZE_MAX / (size_t)height)
    {
        fprintf(stderr,
                "INVALID: Image dimensions overflow.\n");

        goto cleanup;
    }

    totalPixels = (size_t)width * (size_t)height;

    if (totalPixels > SIZE_MAX / sizeof(float) ||
        totalPixels > SIZE_MAX / sizeof(unsigned char))
    {
        fprintf(stderr,
                "INVALID: Pixel buffer size overflow.\n");

        goto cleanup;
    }

    printf("\nReading raster metadata and pixel data...\n\n");

    /* Read bands and NoData information. */

    for (int d = 0; d < DATE_COUNT; d++)
    {
        for (int b = 0; b < BAND_COUNT; b++)
        {
            if (!getNoDataInformation(
                    datasets[d][b],
                    &noDataValues[d][b],
                    &hasNoData[d][b],
                    filePaths[d][b]))
            {
                goto cleanup;
            }

            bandData[d][b] =
                malloc(totalPixels * sizeof(float));

            bandValid[d][b] =
                malloc(totalPixels * sizeof(unsigned char));

            if (bandData[d][b] == NULL ||
                bandValid[d][b] == NULL)
            {
                fprintf(stderr,
                        "ERROR: Band memory allocation failed.\n");

                goto cleanup;
            }

            if (!readBandPixels(
                    datasets[d][b],
                    bandData[d][b],
                    width,
                    height,
                    filePaths[d][b]))
            {
                goto cleanup;
            }

            totalStoredValues += totalPixels;
        }
    }

    printf("\nVALID FOR COMPARISON\n");
    printf("All 8 files opened successfully.\n");
    printf("Image dimensions: %d x %d\n", width, height);
    printf("CRS and geotransform checks passed.\n");
    printf("All raster pixel data were read successfully.\n");

    printf("Total band pixel values stored: %zu\n\n",
           totalStoredValues);

    /* Validate individual band pixels. */

    for (int d = 0; d < DATE_COUNT; d++)
    {
        size_t totalInvalidBandPixels = 0;

        printf("Date: %s\n", dates[d]);

        for (int b = 0; b < BAND_COUNT; b++)
        {
            size_t validCount = 0;
            size_t invalidCount = 0;

            for (size_t i = 0; i < totalPixels; i++)
            {
                int valid = isValidSample(
                    bandData[d][b][i],
                    noDataValues[d][b],
                    hasNoData[d][b]
                );

                bandValid[d][b][i] = (unsigned char)valid;

                if (valid)
                    validCount++;
                else
                    invalidCount++;
            }

            totalInvalidBandPixels += invalidCount;

            printf("%s: valid=%zu, invalid=%zu\n",
                   bandNames[b],
                   validCount,
                   invalidCount);
        }

        printf("Total invalid band-pixel entries: %zu\n\n",
               totalInvalidBandPixels);
    }

    /* Calculate NDWI and NDVI. */

    for (int d = 0; d < DATE_COUNT; d++)
    {
        ndwiData[d] = malloc(totalPixels * sizeof(float));
        ndviData[d] = malloc(totalPixels * sizeof(float));

        ndwiValid[d] = calloc(totalPixels, sizeof(unsigned char));
        ndviValid[d] = calloc(totalPixels, sizeof(unsigned char));

        kmeansLabels[d] =
            malloc(totalPixels * sizeof(unsigned char));

        if (ndwiData[d] == NULL ||
            ndviData[d] == NULL ||
            ndwiValid[d] == NULL ||
            ndviValid[d] == NULL ||
            kmeansLabels[d] == NULL)
        {
            fprintf(stderr,
                    "ERROR: NDWI/NDVI/K-Means memory allocation failed.\n");

            goto cleanup;
        }

        size_t validNDWI = 0;
        size_t invalidNDWI = 0;
        size_t validNDVI = 0;
        size_t invalidNDVI = 0;

        for (size_t i = 0; i < totalPixels; i++)
        {
            float green = bandData[d][GREEN][i];
            float red = bandData[d][RED][i];
            float nir = bandData[d][NIR][i];

            double indexValue;

            if (bandValid[d][GREEN][i] &&
                bandValid[d][NIR][i] &&
                calculateIndex(green, nir, &indexValue) &&
                isfinite((float)indexValue))
            {
                ndwiData[d][i] = (float)indexValue;
                ndwiValid[d][i] = 1;
                validNDWI++;
            }
            else
            {
                ndwiData[d][i] = NAN;
                ndwiValid[d][i] = 0;
                invalidNDWI++;
            }

            if (bandValid[d][NIR][i] &&
                bandValid[d][RED][i] &&
                calculateIndex(nir, red, &indexValue) &&
                isfinite((float)indexValue))
            {
                ndviData[d][i] = (float)indexValue;
                ndviValid[d][i] = 1;
                validNDVI++;
            }
            else
            {
                ndviData[d][i] = NAN;
                ndviValid[d][i] = 0;
                invalidNDVI++;
            }
        }

        printf("Index results for %s:\n", dates[d]);
        printf("NDWI valid pixels: %zu\n", validNDWI);
        printf("NDWI invalid pixels: %zu\n", invalidNDWI);
        printf("NDVI valid pixels: %zu\n", validNDVI);
        printf("NDVI invalid pixels: %zu\n\n", invalidNDVI);
    }

    /* Display sample pixel. */

    printf("Sample pixel at row 0, column 0:\n\n");

    size_t sample = 0;

    for (int d = 0; d < DATE_COUNT; d++)
    {
        printf("Date: %s\n", dates[d]);

        for (int b = 0; b < BAND_COUNT; b++)
        {
            if (bandValid[d][b][sample])
            {
                printf("%s = %.2f\n",
                       bandNames[b],
                       bandData[d][b][sample]);
            }
            else
            {
                printf("%s = INVALID\n", bandNames[b]);
            }
        }

        if (ndwiValid[d][sample])
            printf("NDWI = %.6f\n", ndwiData[d][sample]);
        else
            printf("NDWI = INVALID\n");

        if (ndviValid[d][sample])
            printf("NDVI = %.6f\n", ndviData[d][sample]);
        else
            printf("NDVI = INVALID\n");

        printf("\n");
    }

    /* Otsu thresholding. */

    printf("\nApplying Otsu's Thresholding...\n");

    if (!calculateOtsuThreshold(
            ndwiData,
            ndwiValid,
            DATE_COUNT,
            totalPixels,
            &otsuThreshold))
    {
        goto cleanup;
    }

    printf("Otsu threshold calculated: %.6f\n", otsuThreshold);

    if (!createOutputDirectory())
        goto cleanup;

    /* Generate Otsu maps. */

    if (!createWaterMap(
            datasets[0][GREEN],
            ndwiData[0],
            ndwiValid[0],
            totalPixels,
            width,
            height,
            "outputs/2019-01-09_water_map.tif",
            otsuThreshold))
    {
        fprintf(stderr,
                "ERROR: Pre-flood Otsu water-map generation failed.\n");

        goto cleanup;
    }

    if (!createWaterMap(
            datasets[1][GREEN],
            ndwiData[1],
            ndwiValid[1],
            totalPixels,
            width,
            height,
            "outputs/2019-01-14_water_map.tif",
            otsuThreshold))
    {
        fprintf(stderr,
                "ERROR: Post-flood Otsu water-map generation failed.\n");

        goto cleanup;
    }

    /* Apply morphology to both Otsu water maps. */

    printf("\nApplying morphological operations to Otsu water maps...\n");

    if (!createMorphologicalMap(
            "outputs/2019-01-09_water_map.tif",
            "outputs/2019-01-09_water_map_morphology.tif",
            totalPixels, width, height))
    {
        goto cleanup;
    }

    if (!createMorphologicalMap(
            "outputs/2019-01-14_water_map.tif",
            "outputs/2019-01-14_water_map_morphology.tif",
            totalPixels, width, height))
    {
        goto cleanup;
    }

    /* K-Means clustering. */

    printf("\n====================================\n");
    printf("APPLYING K-MEANS CLUSTERING\n");
    printf("====================================\n");

    printf("Features: NDWI and NDVI\n");
    printf("Number of clusters: %d\n", KMEANS_K);
    printf("Training data: Both dates combined\n");

    if (!calculateKMeans(
            ndwiData,
            ndviData,
            ndwiValid,
            ndviValid,
            kmeansLabels,
            DATE_COUNT,
            totalPixels,
            centroids,
            &waterCluster))
    {
        goto cleanup;
    }

    /* Generate K-Means maps. */

    if (!createKMeansMap(
            datasets[0][GREEN],
            kmeansLabels[0],
            totalPixels,
            width,
            height,
            "outputs/2019-01-09_kmeans_map.tif",
            waterCluster))
    {
        fprintf(stderr,
                "ERROR: Pre-flood K-Means map generation failed.\n");

        goto cleanup;
    }

    if (!createKMeansMap(
            datasets[1][GREEN],
            kmeansLabels[1],
            totalPixels,
            width,
            height,
            "outputs/2019-01-14_kmeans_map.tif",
            waterCluster))
    {
        fprintf(stderr,
                "ERROR: Post-flood K-Means map generation failed.\n");

        goto cleanup;
    }

    /* Apply morphology to both K-Means water maps. */

    printf("\nApplying morphological operations to K-Means water maps...\n");

    if (!createMorphologicalMap(
            "outputs/2019-01-09_kmeans_map.tif",
            "outputs/2019-01-09_kmeans_map_morphology.tif",
            totalPixels, width, height))
    {
        goto cleanup;
    }

    if (!createMorphologicalMap(
            "outputs/2019-01-14_kmeans_map.tif",
            "outputs/2019-01-14_kmeans_map_morphology.tif",
            totalPixels, width, height))
    {
        goto cleanup;
    }

    /* CREATE FINAL FLOOD WATER MAP */

    printf("\n====================================\n");
    printf("CREATING FINAL FLOOD WATER MAP\n");
    printf("====================================\n");

    if (!createFinalFloodMap(
            "outputs/2019-01-09_water_map_morphology.tif",
            "outputs/2019-01-14_water_map_morphology.tif",
            "outputs/2019-01-09_kmeans_map_morphology.tif",
            "outputs/2019-01-14_kmeans_map_morphology.tif",
            "outputs/final_flood_water_map.tif"))
    {
        fprintf(stderr,
                "ERROR: Final flood water map generation failed.\n");

        goto cleanup;
    }

    printf("\n====================================\n");
    /* APPLY DSU TO IDENTIFY CONNECTED FLOOD REGIONS */


    if (!createDSURegions(
"outputs/final_flood_water_map.tif",
"outputs/connected_flood_regions.tif",
"outputs/flood_region_statistics.csv",
"outputs/dsu_summary.txt"))
{
fprintf(stderr, "DSU processing failed.\n");
return EXIT_FAILURE;
}

    if (!createPriorityQueueReport(
            "outputs/flood_region_statistics.csv",
            "outputs/flood_region_priority.csv"))
    {
        fprintf(stderr, "Flood region prioritization failed.\n");
        goto cleanup;
    }
    printf("PROCESSING COMPLETED SUCCESSFULLY!\n");
    printf("====================================\n");

    printf("Otsu threshold: %.6f\n", otsuThreshold);
    printf("Otsu pre-flood map created.\n");
    printf("Otsu post-flood map created.\n");
    printf("K-Means pre-flood map created.\n");
    printf("K-Means post-flood map created.\n");
    printf("Morphological maps created for both dates and both methods.\n");
    printf("Final flood water map created successfully.\n");

    status = EXIT_SUCCESS;

cleanup:

    if (status != EXIT_SUCCESS)
        fprintf(stderr, "\nPROCESSING FAILED.\n");

    for (int d = 0; d < DATE_COUNT; d++)
    {
        free(ndwiData[d]);
        free(ndviData[d]);

        free(ndwiValid[d]);
        free(ndviValid[d]);

        free(kmeansLabels[d]);

        for (int b = 0; b < BAND_COUNT; b++)
        {
            free(bandData[d][b]);
            free(bandValid[d][b]);

            if (datasets[d][b] != NULL)
                GDALClose(datasets[d][b]);
        }
    }

    return status;
}
