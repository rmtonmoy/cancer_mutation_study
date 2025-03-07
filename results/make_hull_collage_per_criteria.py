import os
from PIL import Image, ImageDraw, ImageFont
import math

def create_collage(image_folder, collage_output_path, image_size=(600, 600), images_per_row=10, font_size=20):
    # Get list of image files in the folder
    image_files = [f for f in os.listdir(image_folder) if f.lower().endswith(('png', 'jpg', 'jpeg', 'bmp', 'gif'))]
    
    if len(image_files) == 0:
        print("No valid images found in the folder.")
        return
    
    # Calculate the number of rows needed
    num_images = len(image_files)
    num_rows = math.ceil(num_images / images_per_row)
    
    # Create a new blank image with the correct size for the collage
    collage_width = images_per_row * image_size[0]
    collage_height = num_rows * image_size[1]
    collage_image = Image.new('RGB', (collage_width, collage_height), color=(255, 255, 255))

    # Font setup (use a built-in font if a custom one is not available)
    try:
        font = ImageFont.truetype("arial.ttf", font_size)  # Change path to font if necessary
    except IOError:
        font = ImageFont.load_default()

    # Loop through the images and paste them into the collage
    x_offset = 0
    y_offset = 0

    for i, image_file in enumerate(image_files):
        image_path = os.path.join(image_folder, image_file)
        img = Image.open(image_path)
        
        # Resize image to the specified size (600x600)
        img = img.resize(image_size)

        # Draw the image file name on the image
        draw = ImageDraw.Draw(img)
        text = os.path.splitext(image_file)[0]  # File name without extension
        
        # Get text size using textbbox() (Bounding box)
        text_bbox = draw.textbbox((0, 0), text, font=font)
        text_width = text_bbox[2] - text_bbox[0]
        text_height = text_bbox[3] - text_bbox[1]
        
        # Center the text horizontally and place it near the bottom
        text_x = (image_size[0] - text_width) // 2
        text_y = image_size[1] - text_height - 10  # Place text 10px from the bottom

        # Draw the text in black color
        draw.text((text_x, text_y), text, font=font, fill=(0, 0, 0))  # Black text

        # Paste the image into the collage
        collage_image.paste(img, (x_offset, y_offset))

        # Update offsets for the next image
        x_offset += image_size[0]
        if (i + 1) % images_per_row == 0:
            x_offset = 0
            y_offset += image_size[1]

    # Save the collage image
    collage_image.save(collage_output_path)
    print(f"Collage saved to {collage_output_path}")




# Example usage:
folder_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/visuals_chatgpt/conv_hulls/GERP_BIGGER_THAN_4'  # Path to the folder containing images

output_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/visuals_chatgpt/conv_hulls/GERP_BIGGER_THAN_4__collage_output.jpg'  # Output path for the collage image

create_collage(folder_path, output_path)
