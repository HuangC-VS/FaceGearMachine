# Worm Gear Machining System - Fortran Conversion

This project contains a Fortran conversion of the Mathematica notebook `数控代码-2-两端面-2.nb` for CNC machine tool control in worm gear manufacturing.

## Overview

The original Mathematica notebook implements a complex system for generating NC (Numerical Control) code for machining worm gear end faces (两端面). The Fortran conversion maintains the same mathematical algorithms and coordinate transformations while providing a more efficient, compiled implementation suitable for production use.

## Features

- **Coordinate Transformations**: 4D coordinate system transformations for machine tool positioning
- **NC Code Generation**: Automatic generation of G-code for CNC machines
- **Worm Gear Geometry**: Support for various worm gear parameters and configurations
- **End Face Machining**: Specialized algorithms for machining both positive and negative end faces
- **File I/O**: Export of point coordinates and NC code to files

## Files

- `worm_machining_complete.f90` - Main Fortran source code with all modules and functions
- `Makefile` - Build configuration for easy compilation
- `README.md` - This documentation file

## Dependencies

- Fortran 2008 compatible compiler (gfortran recommended)
- Make utility for building

## Building

### Basic Build
```bash
make
```

### Debug Build
```bash
make debug
```

### Clean Build Artifacts
```bash
make clean
```

### Clean Output Files
```bash
make clean-output
```

## Usage

### Running the Program
```bash
make run
```

Or directly:
```bash
./worm_machining
```

### Program Output

The program generates the following output files:
- `worm_positive_face_points.dat` - Point coordinates for positive end face
- `worm_negative_face_points.dat` - Point coordinates for negative end face
- `worm_positive_face.nc` - NC code for positive end face machining
- `worm_negative_face.nc` - NC code for negative end face machining

## Key Functions

### Coordinate Transformations
- `cr_transform()` - 4D coordinate transformation matrix generation
- `mmr_smw()` - Roller to worm coordinate system transformation
- `mmw_smr()` - Worm to roller coordinate system transformation

### NC Code Generation
- `gen_nc_code_by_point()` - Generate NC code for a single point
- `gen_nc_code_list()` - Generate NC code for a list of points
- `gen_nc_code_rotation()` - Generate NC code for rotation commands

### Point Processing
- `gen_worm_end_face_points()` - Generate points for worm end faces
- `convert_one_way_point_to_return_list()` - Convert to return path format

## Mathematical Background

The system implements several key mathematical concepts:

1. **4D Coordinate Systems**: Uses homogeneous coordinates for 3D transformations
2. **Rotation Matrices**: Implements rotation around X, Y, and Z axes
3. **Translation Matrices**: Handles coordinate system translations
4. **Matrix Operations**: Full 4x4 matrix multiplication and inversion

## Parameters

### Machine Parameters
- `UYFix`, `UZFix` - Machine fixture coordinates
- `WormXOffset`, `WormYOffset` - Worm coordinate offsets
- `RaHeightOffset` - Height offset for machining
- `SafeUX`, `SafeUYNegative`, `SafeUYPositive`, `SafeUZ` - Safe positioning coordinates

### Worm Parameters
- `Dwa` - Worm diameter
- `Tw` - Worm thread width
- `S` - Worm thread spacing
- `TMeanToW` - Mean thread to worm distance

### Roller Parameters
- `Sg`, `Dg` - Roller geometry parameters
- `alphan` - Pressure angle
- `Tg` - Roller thickness

## Coordinate Systems

The system uses multiple coordinate systems:

1. **Machine Coordinate System** - CNC machine reference frame
2. **Worm Coordinate System** - Worm gear reference frame
3. **Roller Coordinate System** - Roller reference frame
4. **External Coordinate System** - External reference frame

## Error Handling

The code includes basic error handling for:
- File I/O operations
- Matrix operations
- Parameter validation

## Performance

The Fortran implementation provides significant performance improvements over the original Mathematica code:
- Compiled execution
- Optimized matrix operations
- Memory-efficient data structures

## Future Enhancements

Potential improvements include:
- Additional worm gear geometries
- More sophisticated error handling
- Real-time machine communication
- Graphical user interface
- Parameter optimization algorithms

## License

This code is provided as-is for educational and research purposes. Please ensure compliance with any applicable licenses for the original Mathematica code.

## Contact

For questions or issues with this Fortran conversion, please refer to the original Mathematica notebook documentation.
