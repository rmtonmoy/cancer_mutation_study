import os
from PIL import Image, ImageDraw, ImageFont
import math
from collections import defaultdict

def create_collages(image_folder, collage_output_path, image_size=(600, 600), images_per_row=12, font_size=30, num_collages=5):
    # Dictionary to group images with the same filename across subfolders
    image_dict = defaultdict(list)
    
    # Traverse the directory to collect images
    for root, _, files in os.walk(image_folder):
        for file in files:
            if file.lower().endswith(('png', 'jpg', 'jpeg', 'bmp', 'gif')):
                image_path = os.path.join(root, file)
                image_dict[file].append((root, image_path))
    
    if not image_dict:
        print("No valid images found in the folder.")
        return
    
    # Flatten the list while maintaining order by filenames
    grouped_images = []
    for filename in sorted(image_dict.keys()):
        grouped_images.extend(image_dict[filename])
    
    # Split images into multiple collages
    total_images = len(grouped_images)
    images_per_collage = math.ceil(total_images / num_collages)
    
    for collage_index in range(num_collages):
        start_idx = collage_index * images_per_collage
        end_idx = min(start_idx + images_per_collage, total_images)
        images_subset = grouped_images[start_idx:end_idx]
        
        if not images_subset:
            break
        
        num_images = len(images_subset)
        num_rows = math.ceil(num_images / images_per_row)
        collage_width = images_per_row * image_size[0]
        collage_height = num_rows * image_size[1]
        collage_image = Image.new('RGB', (collage_width, collage_height), color=(255, 255, 255))
        
        # Font setup
        try:
            font = ImageFont.truetype("arial.ttf", font_size)
        except IOError:
            font = ImageFont.load_default()
        
        # Arrange images in the collage
        x_offset, y_offset = 0, 0
        for i, (folder, image_path) in enumerate(images_subset):
            img = Image.open(image_path).convert("RGB")
            img = img.resize(image_size)
            
            # Overlay text
            draw = ImageDraw.Draw(img)
            text = f"{os.path.basename(folder)}/{os.path.basename(image_path)}"
            text_bbox = draw.textbbox((0, 0), text, font=font)
            text_width, text_height = text_bbox[2] - text_bbox[0], text_bbox[3] - text_bbox[1]
            text_x = (image_size[0] - text_width) // 2
            text_y = image_size[1] - text_height - 10
            draw.text((text_x, text_y), text, font=font, fill=(0, 0, 0))
            
            # Paste the image into the collage
            collage_image.paste(img, (x_offset, y_offset))
            
            # Update offsets
            x_offset += image_size[0]
            if (i + 1) % images_per_row == 0:
                x_offset = 0
                y_offset += image_size[1]
        
        # Save the collage
        output_file = collage_output_path.replace(".jpg", f"_{collage_index + 1}.jpg")
        collage_image.save(output_file)
        print(f"Collage saved to {output_file}")

# Example usage
folder_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/visuals_chatgpt/conv_hulls'  # Replace with your path
output_path = '/scratch/rm54254/BioInfo/phosformer/cancer_mutation_study/results/visuals_chatgpt/conv_hulls/all_in_one.jpg'  # Replace with desired output path
create_collages(folder_path, output_path)
