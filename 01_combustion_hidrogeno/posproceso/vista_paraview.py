"""Corte meridional de temperatura del quemador para ParaView."""

import os

from paraview.simple import (
    ColorBy, GetAnimationScene, GetColorTransferFunction, GetRenderView, GetScalarBar,
    Hide, OpenFOAMReader, RenameSource, Render, Show, Slice, _DisableFirstRenderCameraReset,
)

try:
    from paraview.simple import HideInteractiveWidgets as hide_slice_widget
except ImportError:
    from paraview.simple import Hide3DWidgets as hide_slice_widget


_DisableFirstRenderCameraReset()
case_file = os.environ.get("OPENFOAM_VISTA", os.path.abspath("quemador.foam"))
reader = OpenFOAMReader(FileName=case_file)
reader.MeshRegions = ["internalMesh"]
reader.CellArrays = ["T", "p", "U", "H2", "O2", "H2O", "N2"]
reader.UpdatePipelineInformation()
RenameSource("Quemador OpenFOAM", reader)

section = Slice(Input=reader)
section.SliceType = "Plane"
section.SliceType.Origin = [0, 0, 0]
section.SliceType.Normal = [0, 0, 1]
RenameSource("Corte meridional", section)

scene = GetAnimationScene()
scene.UpdateAnimationUsingDataTimeSteps()
scene.GoToLast()
section.UpdatePipeline()

view = GetRenderView()
Hide(reader, view)
surface = Show(section, view)
ColorBy(surface, ("CELLS", "T"))
temperature = GetColorTransferFunction("T")
temperature.ApplyPreset("Inferno (matplotlib)", True)
surface.RescaleTransferFunctionToDataRange(True, False)
surface.SetScalarBarVisibility(view, True)
legend = GetScalarBar(temperature, view)
legend.Title = "Temperatura [K]"
legend.ComponentTitle = ""

view.CameraParallelProjection = 1
view.CameraPosition = [0.075, 0.015, 1]
view.CameraFocalPoint = [0.075, 0.015, 0]
view.CameraViewUp = [0, 1, 0]
view.CameraParallelScale = 0.059
view.OrientationAxesVisibility = 0
hide_slice_widget(proxy=section.SliceType)
Render(view)
