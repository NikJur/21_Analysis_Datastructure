import os
from PIL import Image, ImageDraw, ImageFont

def create_collage(dir1, dir2, dir3, output_file):
    # Labels for the columns and rows
    column_labels = ["AMBER", "CHARMM", "SIRAH"]
    row_labels = [f"Take_{i}" for i in range(1, 6)]

    # Directories for columns
    directories = [dir1, dir2, dir3]

    # Image size and grid settings
    collage_width = 3  # Columns
    collage_height = 5  # Rows
    image_size = (400, 300)  # Resize images to this size (width, height)
    margin = 10  # Margin between images
    font_path = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"  # Adjust if necessary
    font_size = 20

    # Prepare to load images
    images = []
    for dir_path in directories:
        column_images = []
        for take in row_labels:
            img_path = os.path.join(dir_path, take, "RbsB_opening_angle_vs_time_without_legend.png")
            if os.path.exists(img_path):
                img = Image.open(img_path).resize(image_size)
            else:
                # Create a placeholder image if not found
                img = Image.new("RGB", image_size, (255, 255, 255))
                draw = ImageDraw.Draw(img)
                draw.text((10, 10), "Image Not Found", fill="red")
            column_images.append(img)
        images.append(column_images)

    # Create the collage canvas
    total_width = collage_width * (image_size[0] + margin) - margin
    total_height = collage_height * (image_size[1] + margin) - margin + font_size + margin
    collage = Image.new("RGB", (total_width, total_height + font_size + margin), (255, 255, 255))

    # Draw column labels
    try:
        font = ImageFont.truetype(font_path, font_size)
    except IOError:
        font = ImageFont.load_default()
    draw = ImageDraw.Draw(collage)
    for col_idx, label in enumerate(column_labels):
        label_x = col_idx * (image_size[0] + margin) + image_size[0] // 2
        draw.text((label_x, margin), label, fill="black", anchor="mm", font=font)

    # Draw the images in the grid
    for row_idx, row_label in enumerate(row_labels):
        for col_idx, img in enumerate(images):
            x = col_idx * (image_size[0] + margin)
            y = row_idx * (image_size[1] + margin) + font_size + margin
            collage.paste(img[row_idx], (x, y))


    # Save the collage
    collage.save(output_file)
    print(f"Collage saved as {output_file}")

# Example usage
dir1 = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/20_AMBER/"
dir2 = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/12_AA/1_monomer/"
dir3 = "/ceph/users/akv16273/34_Elcock_13abundant_inEColi/21_Analysis_Datastructure/13_SIRAH/"
output_file = "print_angle_of_opening_collage_3x5_1ba2_A_RbsBonly.png"

create_collage(dir1, dir2, dir3, output_file)
