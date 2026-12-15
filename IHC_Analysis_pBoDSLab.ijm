input = getDirectory("Input directory"); //select the folder including images of the data to be analyzed
list = getFileList(input); //populates file list from selected folder
ll=list.length;
File.setDefaultDir(input);

for (i = 0; i < ll; i++) { //runs a for loop for file list length to open every individual image file in the folder
	strray=newArray("open=",input,"/",toString(list[i])," open_all_series windowless=true");
	opestr=String.join(strray,"");
	run("Bio-Formats Importer", opestr); //opens image files in windowless (no dialogue) fashion with Bio-Formats Importer
}
//input = getDirectory("Input directory"); //start from here if images are already opened
arrt=getList("image.titles");

abodyarr=newArray("Nuclei"); // defines names array for each channel imaged beginning with "Nuclei"
	Dialog.createNonBlocking("What is the imaging bit depth?"); //asks user questions to set up analysis
	Dialog.addNumber("Bit depth:", 8);
	beep();  
	Dialog.show();
	bd=Dialog.getNumber(); //records user provided image bit-depth as "bd"
	Dialog.createNonBlocking("How many stainings in this experiments?");
	Dialog.addNumber("# of antibodies:", 2);
	beep();  
	Dialog.show();
	abodyc=Dialog.getNumber(); //records user provided number of antibodies for experiment as "abodyc" 1 for 1 protein immunostaining etc.
	Dialog.createNonBlocking("Which channel is the nuclear marker?");
	Dialog.addNumber("Nuclei Channel #:", 1);
	beep();  
	Dialog.show();
	charr=newArray(Dialog.getNumber()); //records user provided nuclear stain channel # as first item of channel array: "charr"	
	Dialog.createNonBlocking("What is the analysis method?");
	Dialog.addChoice("Method:", newArray("gradientLOI", "circleROI"));
	beep();  
	Dialog.show();
	choise=Dialog.getChoice(); //records user provided choice as "choise" will ask the user to draw a segmented LOI or a point location accordingly.
	
	mipchannels=newArray(abodyc);
	zchannels=newArray(abodyc);
	for (i = 0; i < abodyc; i++) {
		strray=newArray("Antibody/protein #",toString(i+1),":");
		diastr=String.join(strray,"");
		Dialog.createNonBlocking(diastr);
		Dialog.addString("Name:", "pERK");
		Dialog.addNumber("Channel:", 2); 
		Dialog.addChoice("Analysis:", newArray("MIP","Single Layer"));
		beep();  
		Dialog.show();	
		abodyarr=Array.concat(abodyarr,Dialog.getString());
		charr=Array.concat(charr,Dialog.getNumber());
		analysis = Dialog.getChoice(); //records user prereferred analysis method (maximum intensity projection or single z-stacks as "analysis"
		if (analysis=="MIP") {
			mipchannels[i]=1;
			zchannels[i]=0;}
		if (analysis=="Single Layer") {
			mipchannels[i]=0;
			zchannels[i]=1;}
	}
	

for (im=1; im<arrt.length+1; im++){	 //goes through every single image file opened for analysis
title=getTitle;

extract1="."; //breaks down image file name to read its specific extension
subtitle=substring(title,indexOf(title,extract1)+1, indexOf(title,extract1)+4);
if (subtitle=="lif")
{extract2="- ";
subtitle=substring(title,indexOf(title,extract2)+2, lengthOf(title));}
else {
subtitle=substring(title, 1, indexOf(title,extract1)); //reads the name portion of image file to create a file specific analysis folder
}

folder=input+subtitle+"/";
File.makeDirectory(folder); //creates separate folders for each image file

run("Duplicate...", "title=NewStack.tif duplicate"); //duplicates image file for not working on original file
Stack.getDimensions(width, height, channels, slices, frames); //records 4-D image features
run("Despeckle"); //eliminates speckle noise from each dataset (due to non-specific binding of secondary antibody clumps)

dupstrn=newArray("duplicate channels=",toString(charr[0]));
dupstr0=String.join(dupstrn, "");
run("Duplicate...", dupstr0); //duplicates nuclear counterstain channel

run("32-bit");
run("ROF Denoise", "theta=25"); //applies total variation based denoising method to nuclear marker channel
run("16-bit");
for (k=1;k<=slices;k++){
	setSlice(k);
run("Subtract Background...", "sliding=20"); //subtracts sliding parabola background from nuclear marker channel
run("Enhance Local Contrast (CLAHE)", "blocksize=31 histogram=512 maximum=3 mask=*None*"); //enhances local contrast of nuclear marker channel
}
run("8-bit");
run("Auto Local Threshold", "method=Phansalkar radius=10 parameter_1=0 parameter_2=0 white stack"); //creates a mask by local thresholding from nuclear marker channel designating nuclei pixels
setOption("BlackBackground", true);

for (i = 1; i <= nSlices; i++) {	//loops through each layer of z-stack
    setSlice(i);
    run("Erode"); //eliminates speckled mask artifacts
    run("Fill Holes"); //eliminates holes within nuclear regions
    run("Remove Outliers...", "radius=2 threshold=50 which=Bright"); //eliminates pixelated bright noise in mask channel
    run("Remove Outliers...", "radius=2 threshold=50 which=Dark"); //eliminates pixelated dark noise in mask channel
    run("Dilate"); //sizes up mask to match nuclear signal
}

rename("Nuc_Mask0");
run("Duplicate...", "duplicate");

for (i = 1; i <= nSlices; i++) {	//loops through each layer of z-stack
    setSlice(i);
    run("Erode"); //erodes the nuclear mask channel to eliminate nuclear boundary artifacts
}

	run("16-bit");
	a=(pow(2,bd)-1)/255;
	run("Multiply...", "value=" + a + " stack");//converts mask to 12-bit from 8-bit if data bit depth is 12-bit


saveAs("Tiff", folder+"Nuc_Mask.tif"); //saves nuclear mask image stack into the specific folder for analyzed image

selectWindow("Nuc_Mask0");
run("Duplicate...", "duplicate");

for (i = 1; i <= nSlices; i++) {	//loops through each layer of z-stack
    setSlice(i);
    run("Dilate");
    run("Dilate"); //dilates the nuclear mask by two-pixels to define an envelope crust around nuclei
}
	run("16-bit");
	a=(pow(2,bd)-1)/255;
	run("Multiply...", "value=" + a + " stack");//converts dilated mask image to data bit depth

selectWindow("Nuc_Mask0");
	run("16-bit");
	a=(pow(2,bd)-1)/255;
	run("Multiply...", "value=" + a + " stack"); //converts original (not eroded) mask image to data bit depth

imageCalculator("Difference create stack", "Nuc_Mask0-1","Nuc_Mask0");
saveAs("Tiff", folder+"Cyto_Mask.tif"); //saves crust from 2 mask differences as cytoplasmic mask
selectWindow("Nuc_Mask0-1");
close();
selectWindow("Nuc_Mask0");
close();

for (c = 0; c < abodyc; c++) {
folder1=folder+"/"+abodyarr[c+1]+"/";
File.makeDirectory(folder1); //creates an individual folder for each antibody staining

selectWindow("NewStack.tif"); 
dupstra=newArray("duplicate channels=",toString(charr[c+1]));
dupstr=String.join(dupstra, "");
run("Duplicate...", dupstr); //duplicates specific antibody staining channel
run("Remove Outliers...", "radius=2 threshold=50 which=Bright stack"); //eliminates speckle outliers
run("16-bit");
saveAs("Tiff", folder1+abodyarr[c+1]+".tif"); //saves the antibody channel as a separate tiff image file
imageCalculator("Min create stack", abodyarr[c+1]+".tif","Nuc_Mask.tif"); //creates a nuclear masked image 
selectWindow("Result of "+abodyarr[c+1]+".tif");
saveAs("Tiff", folder1+abodyarr[c+1]+"_Nuc_Masked.tif"); //saves nuclear masked image as separate tiff file

imageCalculator("Min create stack", abodyarr[c+1]+".tif","Cyto_Mask.tif"); //creates a cytoplasmic masked image
selectWindow("Result of "+abodyarr[c+1]+".tif");
saveAs("Tiff", folder1+abodyarr[c+1]+"_Cyto_Masked.tif"); //saves cytoplasmic masked image as separate tiff file
}
	
a0=0;
side=0;
selectWindow(abodyarr[1]+"_Cyto_Masked.tif");
  Dialog.createNonBlocking("How is that sample mounted?");
  Dialog.addChoice("Mounting:", newArray("Lateral","Flat","Skip")); //asks user the mounting style, if flat mounted, it will allow 2 separate LOI or ROIs analyzed for either side of the tissue, if not a single LOI/ROI will be analyzed, or if the sample is damaged, user can select "skip" option to terminate analysis
  beep();  
  Dialog.show();
  mount = Dialog.getChoice();
  if (mount=="Flat") {
  sides=2;
  }
  if (mount=="Lateral") {
  sides=1;
  }
  if (mount=="Skip") {
  sides=0;
  }
  while (side<sides) {
  	if (choise=="gradientLOI") { //if the user chose gradient analysis, they will be asked to draw a segmented poly-line
  		setTool("polyline"); 
  		beep();  
  		waitForUser("Select Line To Analyze, then click OK.");
  		roiManager("Add"); //records user-drawn LOI in ROI manager for further analysis
  		}
  	if (choise=="circleROI") { //if the user chose circle analysis, they will be asked to pinpoint a centre location for 61 micron circle
  		setTool("multipoint");
  		beep();  
  		waitForUser("Select the centre of circle ROI to analyze, then click OK.");
  		Roi.getCoordinates(xpoints, ypoints);
  		run("Select All");
  		getPixelSize(unit, pixelWidth, pixelHeight);
  		rad=Math.floor(61/pixelWidth);
  		makeOval(xpoints[0]-rad,ypoints[0]-rad,2*rad,2*rad);
  		roiManager("Add"); //records a 61 micron radius circle in ROI manager for further analysis
  		}
  	
  	for (c = 0; c < abodyc; c++) { //loops through all antibody channels for analysis
  		folder1=folder+"/"+abodyarr[c+1]+"/";  		
  		if (zchannels[c]==1){ //no maximum intensity projection option, goes through every single z-slice
  			for (j=1; j<slices+1; j++) {
			selectWindow(abodyarr[c+1]+"_Nuc_Masked.tif");	//analysis for nuclear masked channel
			roiManager("Select", 0);
			setSlice(j);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
			updateResults(); //measures "Plot Profile" data along the LOI
			}
			if (choise=="circleROI") {
			roiManager("measure"); //measures intensity mean, etc. within circular ROI
			}
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Nuc_"+toString(j)+toString(side)+".csv"); //saves measurements as CSV file				
			
			selectWindow(abodyarr[c+1]+"_Cyto_Masked.tif"); //analysis for cytoplasmic masked channel
			roiManager("Select", 0);
			setSlice(j);
			run("Clear Results");
	
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
			updateResults();
			}
			if (choise=="circleROI") {
			roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Cyto_"+toString(j)+toString(side)+".csv");
			
			selectWindow(abodyarr[c+1]+".tif");	 //analysis for unmasked channel
			roiManager("Select", 0);
			setSlice(j);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
			updateResults();
			}
			if (choise=="circleROI") {
			roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Unmasked_"+toString(j)+toString(side)+".csv");
			
			selectWindow("Nuc_Mask.tif"); //analysis for nuclear mask itself
			roiManager("Select", 0);
			setSlice(j);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
			updateResults();
			}
			if (choise=="circleROI") {
			roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_Nuc_Mask_"+toString(j)+toString(side)+".csv");
			
			if (choise=="circleROI") { //cell-by-cell segmented mean intensity analysis within circular ROI
				roiManager("Select", 0);
				setSlice(j);				
				run("Duplicate...", "use");
				run("8-bit");
				run("Watershed");
				run("Analyze Particles...", "size=15-150 circularity=0.20-1.00 exclude clear include add"); // identifies individual nuclei ROIs within circularity and size limits
				close();
				selectWindow(abodyarr[c+1]+"_Nuc_Masked.tif");
				makeOval(xpoints[0]-rad,ypoints[0]-rad,2*rad,2*rad);
				setSlice(j);				
				run("Duplicate...", "use");
				roiManager("Measure");
				close();
				saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_NucCells_"+toString(j)+toString(side)+".csv");
				roiManager("save", folder1+"ROICells_"+toString(j)+toString(side)+".zip"); //saves the segmented nuclei for future reference
				roiManager("Delete");
				makeOval(xpoints[0]-rad,ypoints[0]-rad,2*rad,2*rad); //defines circle ROI back
				roiManager("Add");
			}

			selectWindow("Cyto_Mask.tif"); //analysis for cytoplasmic mask itself
			roiManager("Select", 0);
			setSlice(j);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
			updateResults();
			}
			if (choise=="circleROI") {
			roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_Cyto_Mask_"+toString(j)+toString(side)+".csv");			
  		}
  		}
  		if (mipchannels[c]==1){	//maximum intensity projection option, groups 3 z-slices into 1 analysis with MIP		
  		a0=0;
  		for (j=1; j<slices+1; j++) { 
  			a=floor((j-3)/3)+1;	
  			if (a>a0) {
  				str=a*3-1;
  				stp=a*3+1; //slice grouping
		if (stp<slices+1) {
			selectWindow(abodyarr[c+1]+"_Nuc_Masked.tif");	
			run("Z Project...", "start=&str stop=&stp projection=[Max Intensity]"); //performing MIP for nuclear masked channel
			selectWindow("MAX_"+abodyarr[c+1]+"_Nuc_Masked.tif"); 
			roiManager("Select", 0);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
				updateResults();
			}
			if (choise=="circleROI") {
				roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Nuc_"+toString(j+1)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Nuc_"+toString(j)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Nuc_"+toString(j-1)+toString(side)+".csv");
			
			selectWindow(abodyarr[c+1]+"_Cyto_Masked.tif");	
			run("Z Project...", "start=&str stop=&stp projection=[Max Intensity]"); //performing MIP for cytoplasmic masked channel
			selectWindow("MAX_"+abodyarr[c+1]+"_Cyto_Masked.tif"); 
			roiManager("Select", 0);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
				updateResults();
			}
			if (choise=="circleROI") {
				roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Cyto_"+toString(j+1)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Cyto_"+toString(j)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Cyto_"+toString(j-1)+toString(side)+".csv");			
			selectWindow("MAX_"+abodyarr[c+1]+"_Cyto_Masked.tif"); 
			close();
			
			selectWindow("Nuc_Mask.tif");	
			run("Z Project...", "start=&str stop=&stp projection=[Max Intensity]"); //performing MIP for nuclear mask itself
			selectWindow("MAX_Nuc_Mask.tif"); 
			roiManager("Select", 0);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
				profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
				updateResults();
			}
			if (choise=="circleROI") {
				roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_Nuc_Mask_"+toString(j+1)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_Nuc_Mask_"+toString(j)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_Nuc_Mask_"+toString(j-1)+toString(side)+".csv");
			
			selectWindow("MAX_Nuc_Mask.tif"); 
			close();
			selectWindow("MAX_"+abodyarr[c+1]+"_Nuc_Masked.tif");
			close();

			selectWindow("Cyto_Mask.tif");	
			run("Z Project...", "start=&str stop=&stp projection=[Max Intensity]"); //performing MIP for cytoplasmic mask itself
			selectWindow("MAX_Cyto_Mask.tif"); 
			roiManager("Select", 0);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
				profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
				updateResults();
			}
			if (choise=="circleROI") {
			roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_Cyto_Mask_"+toString(j+1)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_Cyto_Mask_"+toString(j)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_Cyto_Mask_"+toString(j-1)+toString(side)+".csv");			
			
			selectWindow("MAX_Cyto_Mask.tif"); 
			close();
			

			selectWindow(abodyarr[c+1]+".tif");	
			run("Z Project...", "start=&str stop=&stp projection=[Max Intensity]"); //performing MIP for unmasked channel
			selectWindow("MAX_"+abodyarr[c+1]+".tif");  
			roiManager("Select", 0);
			run("Clear Results");
			
			if (choise=="gradientLOI") {
			profile = getProfile();
			for (i=0; i<profile.length; i++)
				setResult("Value", i, profile[i]);
				updateResults();
			}
			if (choise=="circleROI") {
				roiManager("measure");
			}
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Unmasked_"+toString(j+1)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Unmasked_"+toString(j)+toString(side)+".csv");
			saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Unmasked_"+toString(j-1)+toString(side)+".csv");
			
			selectWindow("MAX_"+abodyarr[c+1]+".tif"); 
			close();	
			
			}
		}
		a0=floor((j-3)/3)+1;
  		}
  		saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Nuc_1"+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Nuc_"+toString(slices)+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Cyto_1"+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Cyto_"+toString(slices)+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_Nuc_Mask_1"+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_Nuc_Mask_"+toString(slices)+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_Cyto_Mask_1"+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_Cyto_Mask_"+toString(slices)+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Unmasked_1"+toString(side)+".csv");
  		saveAs("Measurements", folder1+"Values_"+abodyarr[c+1]+"_Unmasked_"+toString(slices)+toString(side)+".csv");  		
		}
		}
		roiManager("select", 0);
		roiManager("save selected", folder1+"ROI_"+toString(side)+".roi"); //saves the defined ROI/LOI for future reference
		roiManager("Delete");	
		side=side+1; //goes to the next side of analysis (for flat mounted option)
	}
	//closes all analyzed windows
	selectWindow(title);
	close();
	selectWindow("Nuc_Mask.tif");
	close();
	selectWindow("Cyto_Mask.tif");
	close();
	for (c = 0; c < abodyc; c++) {
		selectWindow(abodyarr[c+1]+".tif");
		close();
		selectWindow(abodyarr[c+1]+"_Nuc_Masked.tif");
		close();
		selectWindow(abodyarr[c+1]+"_Cyto_Masked.tif");
		close();
	}
	selectWindow("NewStack.tif"); 
	close();
} //loops to the next opened image file for analysis

//closes all open analysis/results windows at the end of analysis
wlist = getList("window.titles"); 
for (i=0; i<wlist.length; i++){      
	window = wlist[i]; 
	selectWindow(window); 
	run("Close"); 
	} 