# The same mesh written by VTK 9.7.3 in its default storage format, i.e., appended data encoded in
# base64, once compressed (using several blocks per array) and once uncompressed. Only the whitespace
# was shortened and the optional attributes `RangeMin` and `RangeMax` were removed.
compressed = """
<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian" header_type="UInt32" compressor="vtkZLibDataCompressor">
  <UnstructuredGrid>
    <Piece NumberOfPoints="5" NumberOfCells="2">
      <PointData>
        <DataArray type="Float64" Name="scalar" format="appended" offset="0"/>
        <DataArray type="Float32" Name="vector" NumberOfComponents="3" format="appended" offset="80"/>
      </PointData>
      <CellData>
        <DataArray type="UInt8" Name="id" format="appended" offset="188"/>
      </CellData>
      <Points>
        <DataArray type="Float64" Name="Points" NumberOfComponents="3" format="appended" offset="228"/>
      </Points>
      <Cells>
        <DataArray type="Int64" Name="connectivity" format="appended" offset="352"/>
        <DataArray type="Int64" Name="offsets" format="appended" offset="428"/>
        <DataArray type="UInt8" Name="types" format="appended" offset="472"/>
      </Cells>
    </Piece>
  </UnstructuredGrid>
  <AppendedData encoding="base64">
   _AgAAACAAAAAIAAAAGgAAAA0AAAA=eF6bNRMEdtrPAtMn7Y3B4DKUf9MeABLVECJ4XmNgAIEH9gACBwEgAgAAACAAAAAcAAAAHwAAABwAAAA=eF5jYGiwZ2BgcAAiIG4A4gVAfACIHwAxgyMAUQQFgXheY2AQcGRgUABiAyB2AOIAIE4A4gJHACi3A4g=AQAAACAAAAACAAAACgAAAA==eF5j/wUAAQoBAg==BAAAACAAAAAYAAAADgAAAA4AAAAPAAAAEgAAAA==eF5jYMAHPtgDAAI/ATB4XmNgwAocYAwAAmAAQXheY2DABj7Yw1gAC7cBMHheY2AAgQ/2DCg0AwMAIL4CXw==AgAAACAAAAAYAAAAEwAAABAAAAA=eF5jYIAARijNAqWZoTQAAJAACXheY2SAACYozQKlAQBwAAg=AQAAACAAAAAQAAAADgAAAA==eF5jYYAAdigNAACIAAw=AQAAACAAAAACAAAACgAAAA==eF7jZAUAABkADw==
  </AppendedData>
</VTKFile>
"""

uncompressed = """
<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">
  <UnstructuredGrid>
    <Piece NumberOfPoints="5" NumberOfCells="2">
      <PointData>
        <DataArray type="Float64" Name="scalar" format="appended" offset="0">
        </DataArray>
        <DataArray type="Float32" Name="vector" NumberOfComponents="3" format="appended" offset="64">
          <InformationKey name="L2_NORM_RANGE" location="vtkDataArray" length="2">
            <Value index="0">
              3.7416573868
            </Value>
            <Value index="1">
              24.289915603
            </Value>
          </InformationKey>
        </DataArray>
      </PointData>
      <CellData>
        <DataArray type="UInt8" Name="id" format="appended" offset="156">
        </DataArray>
      </CellData>
      <Points>
        <DataArray type="Float64" Name="Points" NumberOfComponents="3" format="appended" offset="172">
          <InformationKey name="L2_NORM_RANGE" location="vtkDataArray" length="2">
            <Value index="0">
              0
            </Value>
            <Value index="1">
              2
            </Value>
          </InformationKey>
        </DataArray>
      </Points>
      <Cells>
        <DataArray type="Int64" Name="connectivity" format="appended" offset="344"/>
        <DataArray type="Int64" Name="offsets" format="appended" offset="432"/>
        <DataArray type="UInt8" Name="types" format="appended" offset="464"/>
      </Cells>
    </Piece>
  </UnstructuredGrid>
  <AppendedData encoding="base64">
   _KAAAAAAAAACamZmZmZm5P5qZmZmZmck/MzMzMzMz0z+amZmZmZnZPwAAAAAAAOA/PAAAAAAAAAAAAIA/AAAAQAAAQEAAAIBAAACgQAAAwEAAAOBAAAAAQQAAEEEAACBBAAAwQQAAQEEAAFBBAABgQQAAcEE=AgAAAAAAAAAH+g==eAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAADwPwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAPA/AAAAAAAAAAAAAAAAAADwPwAAAAAAAPA/AAAAAAAAAAA=OAAAAAAAAAAAAAAAAAAAAAEAAAAAAAAABAAAAAAAAAADAAAAAAAAAAEAAAAAAAAAAgAAAAAAAAAEAAAAAAAAAA==EAAAAAAAAAAEAAAAAAAAAAcAAAAAAAAAAgAAAAAAAAAJBQ==
  </AppendedData>
</VTKFile>
"""

@testset "$name" for (name, file_contents) in (("compressed", compressed),
                                               ("uncompressed", uncompressed))
  path = joinpath(TEST_EXAMPLES_DIR, "base64_$name.vtu")
  write(path, strip(file_contents))
  vtk = VTKFile(path)

  @test get_points(vtk) == [0 1 2 0 1; 0 0 0 1 1; 0 0 0 0 0]
  @test get_cells(vtk).connectivity == [1, 2, 5, 4, 2, 3, 5]
  @test get_cells(vtk).offsets == [4, 7]
  @test get_cells(vtk).types == [9, 5]
  @test get_data(get_point_data(vtk)["scalar"]) == [0.1, 0.2, 0.3, 0.4, 0.5]
  @test get_data(get_point_data(vtk)["vector"]) == reshape(1:15, 3, 5)
  @test get_data(get_cell_data(vtk)["id"]) == [7, 250]
end
