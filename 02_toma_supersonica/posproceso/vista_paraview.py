"""Vista meridional de Mach para ejecutar en ParaView o pvpython."""

import os

from paraview.simple import (
    ColorBy, GetAnimationScene, GetColorTransferFunction, GetRenderView, GetScalarBar,
    Hide, OpenFOAMReader, RenameSource, Render, SaveState, Show, Slice,
    _DisableFirstRenderCameraReset,
)


try:
    from paraview.simple import HideInteractiveWidgets as hide_slice_widget
except ImportError:
    from paraview.simple import Hide3DWidgets as hide_slice_widget

_DisableFirstRenderCameraReset()

case_file = os.environ.get("OPENFOAM_VISTA", os.path.abspath("toma.foam"))
reader = OpenFOAMReader(FileName=case_file)
reader.MeshRegions = ["internalMesh"]
reader.CellArrays = ["Ma", "p", "T", "U", "rho"]
reader.UpdatePipelineInformation()
RenameSource("Caso OpenFOAM", reader)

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
ColorBy(surface, ("CELLS", "Ma"))
mach = GetColorTransferFunction("Ma")
mach.ApplyPreset("Viridis (matplotlib)", True)
mach.RescaleTransferFunction(0, 2.5)
surface.SetScalarBarVisibility(view, True)
legend = GetScalarBar(mach, view)
legend.Title = "Mach local"
legend.ComponentTitle = ""

view.CameraParallelProjection = 1
view.CameraPosition = [0.0275, 0.090, 1]
view.CameraFocalPoint = [0.0275, 0.090, 0]
view.CameraViewUp = [0, 1, 0]
view.CameraParallelScale = 0.108
view.OrientationAxesVisibility = 0
hide_slice_widget(proxy=section.SliceType)
Render(view)

state = os.environ.get("OPENFOAM_ESTADO")
if state:
    SaveState(state)
