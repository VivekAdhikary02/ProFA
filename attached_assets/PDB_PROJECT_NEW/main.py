from fastapi import FastAPI, File, UploadFile, Form, Request  # Include Request
from fastapi.responses import HTMLResponse
from fastapi.templating import Jinja2Templates
from fastapi.staticfiles import StaticFiles
from pathlib import Path
import shutil
import math

app = FastAPI()
templates = Jinja2Templates(directory="templates")

# Mount static files for CSS
app.mount("/static", StaticFiles(directory="static"), name="static")


# Function to parse PDB file and calculate angles (based on your code)
def parse_pdb_file_and_calculate_angles(file_path):
    with open(file_path, 'r') as pdb_file:
        lines = pdb_file.readlines()

    data = {'serial': [], 'name': [], 'residue_name': [], 'chain_id': [], 'residue_number': [], 'x': [], 'y': [],
            'z': []}
    for line in lines:
        if line.startswith('ATOM'):
            data['serial'].append(int(line[6:11].strip()))
            data['name'].append(line[12:16].strip())
            data['residue_name'].append(line[17:20].strip())
            data['chain_id'].append(line[21].strip())
            data['residue_number'].append(int(line[22:26].strip()))
            data['x'].append(float(line[30:38].strip()))
            data['y'].append(float(line[38:46].strip()))
            data['z'].append(float(line[46:54].strip()))

    # Filter data for "CA" atoms
    filtered_data = {key: [] for key in data.keys()}
    for i, name in enumerate(data['name']):
        if name == 'CA':
            for key in data.keys():
                filtered_data[key].append(data[key][i])

    # Calculate angles
    angles = []
    for i in range(len(filtered_data['x']) - 2):
        vector1 = [
            filtered_data['x'][i + 1] - filtered_data['x'][i],
            filtered_data['y'][i + 1] - filtered_data['y'][i],
            filtered_data['z'][i + 1] - filtered_data['z'][i],
        ]
        vector2 = [
            filtered_data['x'][i + 2] - filtered_data['x'][i + 1],
            filtered_data['y'][i + 2] - filtered_data['y'][i + 1],
            filtered_data['z'][i + 2] - filtered_data['z'][i + 1],
        ]
        dot_product = sum(v1 * v2 for v1, v2 in zip(vector1, vector2))
        magnitude1 = math.sqrt(sum(v1 ** 2 for v1 in vector1))
        magnitude2 = math.sqrt(sum(v2 ** 2 for v2 in vector2))
        angle_rad = math.acos(dot_product / (magnitude1 * magnitude2))
        angles.append(180.0 - math.degrees(angle_rad))

    filtered_data['angles'] = angles

    # Get the 10 smallest angles
    smallest_10_angles = sorted(angles)[:10]
    smallest_data = {key: [] for key in filtered_data.keys()}
    for angle in smallest_10_angles:
        index = filtered_data['angles'].index(angle)
        for key in filtered_data.keys():
            smallest_data[key].append(filtered_data[key][index])

    return smallest_data


# Route for uploading PDB file
@app.get("/", response_class=HTMLResponse)
async def upload_form(request: Request):  # Add request parameter here
    return templates.TemplateResponse("upload.html", {"request": request})


@app.post("/upload/")
async def upload_pdb(request: Request, file: UploadFile = File(...)):  # Add request parameter here
    # Save the uploaded file
    file_location = f"temp/{file.filename}"
    with open(file_location, "wb") as buffer:
        shutil.copyfileobj(file.file, buffer)

    # Parse file and calculate angles
    result = parse_pdb_file_and_calculate_angles(file_location)

    return templates.TemplateResponse("result.html", {"request": request, "result": result})
