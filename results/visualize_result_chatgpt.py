import os
import json
from pathlib import Path

# Function to generate HTML for a single JSON file
def generate_json_page(json_file_path, json_data):
    json_file_name = json_file_path.stem
    html_content = f"""
    <html>
    <head>
        <title>{json_file_name} - Data</title>
        <style>
            body {{
                font-family: Arial, sans-serif;
                margin: 20px;
                background-color: #f4f4f9;
            }}
            h1 {{
                text-align: center;
                color: #4CAF50;
            }}
            table {{
                width: 50%;
                margin: 20px auto;
                border-collapse: collapse;
                text-align: center;
            }}
            th, td {{
                padding: 10px;
                border: 1px solid #ddd;
                text-align: center;
            }}
            th {{
                background-color: #4CAF50;
                color: white;
            }}
            tr:nth-child(even) {{
                background-color: #f2f2f2;
            }}
            .first-column {{
                background-color: #4CAF50;
                color: white;
            }}
            .back-button {{
                display: block;
                text-align: center;
                margin: 20px;
                font-size: 18px;
            }}
        </style>
    </head>
    <body>
        <h1>{json_file_name} Data</h1>
        <div>
    """

    # Iterate over each Uniprot ID and its 3x3 matrix
    for uniprot_id, matrix in json_data.items():
        html_content += f'<h3><a href="conv_hulls/{json_file_name}/{uniprot_id}.png">Uniprot ID: {uniprot_id}</a></h3>'

        html_content += "<table>"
        
        # Add the header row for the matrix (with an extra column for the row header)
        html_content += "<tr><td></td><th>Uncertain(A)</th><th>Positive(A)</th><th>Negative(A)</th></tr>"
        
        # Add data rows for the matrix, with an additional column header in the first column
        headers = ["Uncertain(B)", "Positive(B)", "Negative(B)"]
        for i, row in enumerate(matrix):
            html_content += "<tr>"
            
            # First column with header (green background for first column)
            html_content += f"<td class='first-column'>{headers[i]}</td>"
            
            # Other cells in the row
            for j, cell in enumerate(row):
                if j == 0:
                    # Set background color for the first cell in each row
                    html_content += f"<td style='background-color: #f4f4f9;'>{cell}</td>"
                else:
                    html_content += f"<td>{cell}</td>"
            
            html_content += "</tr>"
        
        html_content += "</table>"

    html_content += """
        <div class="back-button">
            <a href="index.html">Back to List</a>
        </div>
    </body>
    </html>
    """

    # Save the generated HTML to a file
    with open(f'visuals_chatgpt/{json_file_name}.html', 'w') as f:
        f.write(html_content)



# Function to generate the main index.html page
def generate_index_page(json_files):
    html_content = """
    <html>
    <head>
        <title>List of Criterias</title>
        <style>
            body {
                font-family: Arial, sans-serif;
                margin: 20px;
                background-color: #f4f4f9;
            }
            h1 {
                text-align: center;
                color: #4CAF50;
            }
            ul {
                list-style-type: none;
                padding: 0;
            }
            li {
                margin: 10px;
                padding: 10px;
                background-color: #ffffff;
                border: 1px solid #ddd;
                border-radius: 5px;
                text-align: center;
            }
            li a {
                text-decoration: none;
                color: #4CAF50;
                font-size: 18px;
            }
            li a:hover {
                color: #45a049;
            }
        </style>
    </head>
    <body>
        <h1>List of Criterias</h1>
        <ul>
    """

    # Add each JSON file as a link
    for json_file in json_files:
        json_file_name = json_file.stem
        html_content += f'<li><a href="{json_file_name}.html">{json_file_name}</a></li>'

    html_content += """
        </ul>
    </body>
    </html>
    """

    # Save the main index page
    with open('visuals_chatgpt/index.html', 'w') as f:
        f.write(html_content)

def main(folder_path):
    # Create an 'output' directory to store the HTML files
    output_dir = Path('visuals_chatgpt')
    output_dir.mkdir(exist_ok=True)

    # Get all JSON files in the provided folder
    folder = Path(folder_path)
    json_files = [f for f in folder.glob('*.json')]

    # Process each JSON file
    for json_file in json_files:
        with open(json_file, 'r') as f:
            data = json.load(f)
        generate_json_page(json_file, data)

    # Generate the main index page with links to all JSON files
    generate_index_page(json_files)

    print("HTML files have been generated successfully!")

if __name__ == '__main__':
    folder_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/grouped_by_filters/jsons'
    main(folder_path)
