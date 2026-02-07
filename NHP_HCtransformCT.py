# Puts a (CT) scan of a monkey head into Horsley-Clarke stereotaxic space
# based on markups of the ear bars and orbital ridges
# Chris Klink: c.klink@nin.knaw.nl

import numpy as np

# This requires the following nodes to exist
# 1. A Markups Point list called 'HC' with the following points:
# (the order matters, names do not)
#   1. Left ear bar
#   2. Right ear bar
#   3. Left orbital ridge
#   4. Right oribital ridge
#   5. Point superior to HC plane (or skull)
# 2. A scan volume (typically CT) called 'CT''

# ==========================================================
# CONFIGURATION
# ==========================================================
# Positive value: Eye bars are ABOVE ear bars
# Negative value: Eye bars are BELOW ear bars (Standard for many frames)
# Set to 0.0 for a perfect Frankfurt Plane alignment
VERTICAL_OFFSET = 0.0  # value in mm
# ==========================================================

# 1. Get the markups node
markupNode = slicer.util.getNode('HC')
if markupNode.GetNumberOfControlPoints() < 5:
    print("Error: Please place 5 points (L Ear, R Ear, L Eye, R Eye, Superior)")
else:
    # 2. Get coordinates
    pts = [np.array(markupNode.GetNthControlPointPosition(i)) for i in range(5)]

    # 3. Define the H-C Origin (midpoint of Inter-aural Line)
    origin = (pts[0] + pts[1]) / 2.0

    # X-axis (Right to Left direction)
    x_axis = pts[0] - pts[1]
    x_axis /= np.linalg.norm(x_axis)

    # Calculate the Eye vector (Reference for Anterior direction)
    eye_midpoint = (pts[2] + pts[3]) / 2.0
    v_anterior_ref = eye_midpoint - origin

    # 4. Determine the Z-axis (Superior-Inferior)
    # Temporary Z via cross product
    z_temp = np.cross(x_axis, v_anterior_ref)
    z_temp /= np.linalg.norm(z_temp)

    # CHECK ORIENTATION: Ensure Z points toward the 5th point (Superior)
    v_superior_ref = pts[4] - origin
    if np.dot(z_temp, v_superior_ref) < 0:
        z_temp = -z_temp

    # Adjust the anterior reference by the vertical offset 
    # to find the TRUE "Frame Horizontal"
    corrected_eye_vector = v_anterior_ref - (VERTICAL_OFFSET * z_temp)
    
    # Final Y-axis (Anterior-Posterior) follows the frame rails
    y_axis = corrected_eye_vector / np.linalg.norm(corrected_eye_vector)

    # Recalculate final Z-axis to ensure perfect orthonormality
    z_axis = np.cross(x_axis, y_axis)
    if np.dot(z_axis, v_superior_ref) < 0:
        z_axis = -z_axis

    # CHECK ORIENTATION: Ensure Y points toward the eyes (Anterior)
    if np.dot(y_axis, v_anterior_ref) < 0:
        y_axis = -y_axis

    # 6. Create the Transformation Matrix
    matrix = vtk.vtkMatrix4x4()
    axes = [x_axis, y_axis, z_axis]
    for i in range(3):
        for j in range(3):
            matrix.SetElement(j, i, axes[i][j])
        matrix.SetElement(i, 3, origin[i])

    # 7. Apply the Transform
    transformNode = slicer.mrmlScene.AddNewNodeByClass('vtkMRMLTransformNode', 'HC_Transform')
    transformNode.SetMatrixTransformToParent(matrix)
    transformNode.Inverse()

    # Apply to your volume
    volumeNode = slicer.util.getNode('CT')
    volumeNode.SetAndObserveTransformNodeID(transformNode.GetID())
    
    print(f"Alignment complete with {VERTICAL_OFFSET}mm Vertical Offset.")