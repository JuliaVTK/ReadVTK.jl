# Write the same data in the default format (appended binary data) and in ASCII format
points = rand(3, 5)
cells = [
  MeshCell(VTKCellTypes.VTK_TRIANGLE, [1, 4, 2]),
  MeshCell(VTKCellTypes.VTK_QUAD, [2, 4, 3, 5]),
]

ascii_options = (; compress = false, append = false, ascii = true)

function write_unstructured(path; options...)
  vtk_grid(path, points, cells; options...) do vtk
    vtk["scalar", VTKPointData()] = [1.0e-300, -0.1, 1 / 3, NaN, Inf]
    vtk["vector", VTKPointData()] = reshape(collect(1.0f0:15.0f0) ./ 7, 3, 5)
    vtk["integer", VTKCellData()] = [typemin(Int), typemax(Int)]
    vtk["byte", VTKCellData()] = UInt8[0, 255]
    vtk["time", VTKFieldData()] = 0.1
    return nothing
  end
end

write_unstructured(joinpath(TEST_EXAMPLES_DIR, "default"))
write_unstructured(joinpath(TEST_EXAMPLES_DIR, "ascii"); ascii_options...)

@testset "unstructured grid" begin
  vtk = VTKFile(joinpath(TEST_EXAMPLES_DIR, "default.vtu"))
  vtk_ascii = VTKFile(joinpath(TEST_EXAMPLES_DIR, "ascii.vtu"))

  @test get_points(vtk_ascii) == get_points(vtk)
  @test get_cells(vtk_ascii).connectivity == get_cells(vtk).connectivity
  @test get_cells(vtk_ascii).offsets == get_cells(vtk).offsets
  @test get_cells(vtk_ascii).types == get_cells(vtk).types

  for get_section in (get_point_data, get_cell_data, get_field_data)
    section = get_section(vtk)
    section_ascii = get_section(vtk_ascii)
    @test keys(section_ascii) == keys(section)
    for name in keys(section)
      data = get_data(section[name])
      data_ascii = get_data(section_ascii[name])
      @test eltype(data_ascii) == eltype(data)
      # Use `isequal` since the data contain `NaN`
      @test isequal(data_ascii, data)
    end
  end
end

@testset "rectilinear grid" begin
  x, y, z = sort(rand(4)), sort(rand(3)), sort(rand(2))
  scalar = rand(4, 3, 2)
  vector = rand(3, 4, 3, 2)
  path = joinpath(TEST_EXAMPLES_DIR, "ascii_rectilinear")
  vtk_grid(path, x, y, z; ascii_options...) do vtk
    vtk["scalar"] = scalar
    vtk["vector"] = vector
    return nothing
  end

  vtk = VTKFile(path * ".vtr")
  @test get_coordinates(vtk) == (x, y, z)
  @test get_data_reshaped(get_point_data(vtk)["scalar"]) == scalar
  @test get_data_reshaped(get_point_data(vtk)["vector"]) == vector
end

@testset "additional XML tags" begin
  # VTK can store further information about an array in additional XML tags next to the data
  path = joinpath(TEST_EXAMPLES_DIR, "ascii_information.vti")
  write(path,
        """
        <?xml version="1.0"?>
        <VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" header_type="UInt64">
          <ImageData WholeExtent="0 1 0 1 0 0" Origin="0 0 0" Spacing="1 1 1">
            <Piece Extent="0 1 0 1 0 0">
              <PointData>
                <DataArray type="Float64" Name="velocity" NumberOfComponents="2" format="ascii">
                  1 2 3 4 5 6
                  7 8
                  <InformationKey name="L2_NORM_RANGE" location="vtkDataArray" length="2">
                    <Value index="0">
                      2.2360679775
                    </Value>
                    <Value index="1">
                      10.630145813
                    </Value>
                  </InformationKey>
                </DataArray>
              </PointData>
            </Piece>
          </ImageData>
        </VTKFile>
        """)

  data = get_data(get_point_data(VTKFile(path))["velocity"])
  @test data == [1 3 5 7; 2 4 6 8]
end
