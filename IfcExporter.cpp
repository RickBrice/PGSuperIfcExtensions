///////////////////////////////////////////////////////////////////////
// IFC Extension for PGSuper
// Copyright © 1999-2026  Washington State Department of Transportation
//                        Bridge and Structures Office
//
// This program is free software; you can redistribute it and/or modify
// it under the terms of the Alternate Route Open Source License as 
// published by the Washington State Department of Transportation, 
// Bridge and Structures Office.
//
// This program is distributed in the hope that it will be useful, but 
// distribution is AS IS, WITHOUT ANY WARRANTY; without even the implied 
// warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See 
// the Alternate Route Open Source License for more details.
//
// You should have received a copy of the Alternate Route Open Source 
// License along with this program; if not, write to the Washington 
// State Department of Transportation, Bridge and Structures Office, 
// P.O. Box  47340, Olympia, WA 98503, USA or e-mail 
// Bridge_Support@wsdot.wa.gov
///////////////////////////////////////////////////////////////////////
#include "stdafx.h"
#include "IfcExporter.h"
#include "IfcAlignmentBuilder.h"
#include "Referents.h"
#include "Classifications.h"
#include "QuantitySets.h"
#include "Units.h"
#include "Rebar.h"
#include "RebarRelationshipBatch.h"
#include "GirderSheets.h"
#include "Materials.h"
#include "ConstructionSequence.h"

#include <IFace/Tools.h>
#include <IFace\VersionInfo.h>
#include <IFace\DocumentType.h>
#include <IFace\PrestressForce.h>

#include "Georeferencing.h"
#include "MapConversion.h"


#include <EAF/AutoProgress.h>
#include <PsgLib\PrecastSegmentData.h>
#include <psgLib/GirderLibraryEntry.h>
#include <WBFLGenericBridgeTools.h>
#include <PsgLib\BridgeDescription2.h>
#include <Plugins\BeamFamilyCLSID.h>
#include <GeomModel/GeomModel.h>

// Reports an export step in the progress window. The window is created on this (the main) thread, so it appears and
// repaints only when it's given a message: a long export without them looks hung.
static void ReportProgress(std::shared_ptr<WBFL::EAF::Broker> pBroker, LPCTSTR lpszMsg)
{
   GET_IFACE2(pBroker, IEAFProgress, pProgress);
   pProgress->UpdateMessage(lpszMsg);
}

static void ReportSegmentProgress(std::shared_ptr<WBFL::EAF::Broker> pBroker, const CSegmentKey& segmentKey, LPCTSTR lpszStep)
{
   std::_tostringstream os;
   os << _T("Exporting ") << GIRDER_LABEL(segmentKey) << _T(", Segment ") << LABEL_SEGMENT(segmentKey.segmentIndex) << _T(": ") << lpszStep;
   ReportProgress(pBroker, os.str().c_str());
}

constexpr Float64 gs_InsideBendRadius = 0.01; // dummy inside bend radius.

constexpr IndexType NUM_DECK_SECTIONS = 10;
constexpr IndexType NUM_HAUNCH_SECTIONS = 10; // cross sections along each segment for the haunch solids

#define CLOCKWISE 0
#define COUNTERCLOCKWISE 1
// Names an exported element for round trips (IfcRoundTrip.h)
template <typename T>
void Identify(const CIfcExportOptions& options, const std::string& key, const T& element)
{
   if (options.export_identities && element)
      (*options.export_identities)[key].push_back(element.id());
}

IfcExport::Schema::IfcMaterial GetExportRebarMaterial(IfcExport::File& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const WBFL::Materials::Rebar& rebar)
{
   return GetRebarMaterial<IfcExport::Schema>(file, pBroker, options, &rebar);
}

SegmentIDType GetSegmentID(std::shared_ptr<WBFL::EAF::Broker> pBroker, const CSegmentKey& segmentKey)
{
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   return pIBridgeDesc->GetPrecastSegmentData(segmentKey)->GetID();
}

int GetVertexOrdering(IShape* pShape)
{
    Float64 area;

    // Initialize and check for null polygon.
    area = 0;

    CComPtr<IPoint2dCollection> points;
    pShape->get_PolyPoints(&points);

    IndexType cPoints;
    points->get_Count(&cPoints);

    if (cPoints < 3)
    {
        return CLOCKWISE;
    }

    Float64 x0, y0;
    Float64 x1, y1;
    Float64 dy, dx;
    Float64 ar, at;

    // loop over all points - make sure of closure
    IndexType idx0, idx1;
    idx0 = 0;
    idx1 = 1;

    bool loop = true;
    bool last_round = false;

    while (loop)
    {
        CComPtr<IPoint2d> p0;
        CComPtr<IPoint2d> p1;

        points->get_Item(idx0, &p0);
        points->get_Item(idx1, &p1);

        p0->Location(&x0, &y0);
        p1->Location(&x1, &y1);

        dx = x1 - x0;
        dy = y1 - y0;

        ar = dx * y0;
        at = 0.5 * dy * dx;

        area += (ar + at);

        // loop termination test - need to go one more iteration if loop is not closed
        if (last_round)
        {
            // just finished closure loop. time to quit
            loop = false;
        }
        else
        {
            // increment for next go-around
            idx0++;
            idx1++;

            if (idx0 == cPoints - 1)
            {
                idx0 = cPoints - 1;
                idx1 = 0;

                // check if extra loop is required for closure
                CComPtr<IPoint2d> pStart;
                CComPtr<IPoint2d> pEnd;
                points->get_Item(idx1, &pStart);
                points->get_Item(idx0, &pEnd);

                if (pStart->SameLocation(pEnd) == S_FALSE)
                {
                    // one more loop to close poly
                    last_round = true;
                }
                else
                {
                    // loop is closed - just quit
                    loop = false;
                }
            }
        }
    }     // while

    if (area < 0)
    {
        return COUNTERCLOCKWISE;
    }
    else
    {
        return CLOCKWISE;
    }
}

template <typename Schema>
typename Schema::IfcCurve CreatePolyline(hierarchy_helper<Schema>& file, IPoint2dCollection* polyPoints)
{
   std::vector<typename Schema::IfcCartesianPoint> points;
   IndexType nPoints;
   polyPoints->get_Count(&nPoints);

   if (nPoints < 3)
      return {}; // there must be at least 3 points in the cross section or this isn't a polygon cross section

   for (IndexType idx = 0; idx < nPoints; idx++)
   {
      CComPtr<IPoint2d> point;
      polyPoints->get_Item(idx, &point);
      points.push_back(ConvertPoint<Schema>(file, point, true/*mirror about Y axis*/));
   }

   return file.create<typename Schema::IfcPolyline>().initialize(points);
}

template <typename Schema>
typename Schema::IfcCurve CreatePolyline(hierarchy_helper<Schema>& file, IShape* shape, const CIfcExportOptions& options,double cut_angle = PI_OVER_2)
{
   CComPtr<IPoint2dCollection> polyPoints;
   shape->get_PolyPoints(&polyPoints);

   if (GetVertexOrdering(shape) == COUNTERCLOCKWISE)
   {
      polyPoints->Reverse();
   }

   std::vector<typename Schema::IfcCartesianPoint> points;
   IndexType nPoints;
   polyPoints->get_Count(&nPoints);

   if (nPoints < 3)
      return {}; // there must be at least 3 points in the cross section or this isn't a polygon cross section

   // polygon must be closed and it must be closed by reference, not different points at same location
   CComPtr<IPoint2d> first, last;
   polyPoints->get_Item(0, &first);
   polyPoints->get_Item(nPoints - 1, &last);
   if (first->SameLocation(last) == S_OK)
   {
      // first and last point are at same location so polyPoints is a closed polygon
      // reduce the number of points traversed by 1 so points is open
      nPoints--;
   }

   for (IndexType idx = 0; idx < nPoints; idx++)
   {
      CComPtr<IPoint2d> point;
      polyPoints->get_Item(idx, &point);

      double x, y;
      point->Location(&x, &y);
      x /= sin(cut_angle);
      CComPtr<IPoint2d> new_point;
      new_point.CoCreateInstance(CLSID_Point2d);
      new_point->Move(x, y);

      points.push_back(ConvertPoint<Schema>(file, new_point,true/*mirror about Y axis*/));
   }

   // we know that points is open (last point is not the same as the first)
   // the polygon must be closed by reference
   points.push_back(points.front());

   typename Schema::IfcCurve curve;
   if (options.sweep_profile == CIfcExportOptions::SweepProfile::IndexedPolyCurve)
   {
      std::vector<std::vector<double>> vpoints;
      for (auto& point : points)
      {
         auto coord = point.Coordinates();
         vpoints.emplace_back(coord);
      }
      auto point_list = file.create<typename Schema::IfcCartesianPointList2D>().initialize(vpoints,std::nullopt);
      curve = file.create<typename Schema::IfcIndexedPolyCurve>().initialize(point_list,std::nullopt,false);
   }
   else
   {
      curve = file.create<typename Schema::IfcPolyline>().initialize(points);
   }

   return curve;
}


// The outer outline of a girder's section (without voids), oriented and in girder section coordinates (origin at the top
// of the CL girder, x to the right looking ahead along the girder, y up), as the girder solids are exported
CComPtr<IShape> GetGirderSectionShape(std::shared_ptr<IShapes> pShapes, const pgsPointOfInterest& poi, IntervalIndexType intervalIdx)
{
   CComPtr<IShape> shape;
   IndexType gdrIdx, slabIdx;
   pShapes->GetSegmentShape(intervalIdx, poi, true/*orient*/, pgsTypes::scGirder, &shape, &gdrIdx, &slabIdx);

   CComQIPtr<ICompositeShape> composite(shape);
   CComPtr<ICompositeShapeItem> shapeItem;
   composite->get_Item(gdrIdx, &shapeItem);

   CComPtr<IShape> gdrShape;
   CComPtr<IShape> _gdrShape;
   shapeItem->get_Shape(&_gdrShape);
   CComQIPtr<ICompositeShape> compGdrShape(_gdrShape);
   if (compGdrShape)
   {
      CComPtr<ICompositeShapeItem> compItem;
      compGdrShape->get_Item(0, &compItem);
      compItem->get_Shape(&gdrShape);
   }
   else
   {
      gdrShape = _gdrShape;
   }
   return gdrShape;
}

template <typename Schema>
typename Schema::IfcProfileDef CreateSectionProfile(hierarchy_helper<Schema>& file, std::shared_ptr<IShapes> pShapes,const pgsPointOfInterest& poi,IntervalIndexType intervalIdx, const CIfcExportOptions& options,double cut_angle=PI_OVER_2)
{
   auto gdrShape = GetGirderSectionShape(pShapes, poi, intervalIdx);

   auto polyline = CreatePolyline<Schema>(file, gdrShape, options, cut_angle);
   auto girder_section = file.create<typename Schema::IfcArbitraryClosedProfileDef>().initialize(Schema::IfcProfileTypeEnum::IfcProfileType_AREA, std::string("CrossSectionProfile"), polyline);

   return girder_section;
}

// The IfcTendonType of a strand. It's created for the first strand with the strand material and type property values
// (e.g. its debonding) and shared by the strands after it. usBridge has a strand's data on its type, not on the
// strand (usBrSpec_Classes.ids): the mapping table's type property sets of the tendon role, the material, and the
// classification. The first type of a strand material has the material's name (see GetStrandMaterialName), the
// others get " (2)", and so on.
template <typename Schema>
typename Schema::IfcTendonType GetTendonType(hierarchy_helper<Schema>& file, const CIfcExportOptions& options, const ExportContext& context, typename Schema::IfcMaterial material, RebarRelationshipBatch<Schema>& rebar_batch)
{
   USES_CONVERSION;
   const auto* pStrand = context.strand;
   std::string base_name(T2A(pStrand->GetName().c_str()));

   std::string key = base_name + "|" + std::to_string(material.id()) + "|" + GetTypePropertySignature(ElementKind::Tendon, context);
   auto& session = CIfcExportSession::Current();
   if (auto found = session.tendon_types.find(key); found != session.tendon_types.end())
      return file.instance_by_id(found->second).template as<typename Schema::IfcTendonType>();

   auto count = ++session.type_names[base_name];
   std::string name = (count == 1 ? base_name : base_name + " (" + std::to_string(count) + ")");

   auto property_sets = CreateTypePropertySets<Schema>(file, ElementKind::Tendon, context);
   std::optional<std::vector<typename Schema::IfcPropertySetDefinition>> has_property_sets;
   if (!property_sets.empty())
      has_property_sets = property_sets;

   auto tendon_type = file.create<typename Schema::IfcTendonType>().initialize(
      ifcopenshell::global_id(),
      {},
      name, /*Name*/
      std::nullopt, /*Description*/
      std::string("IfcTendon/STRAND"), /*ApplicableOccurrence*/
      has_property_sets, /*HasPropertySets*/
      std::nullopt, /*RepresentationMaps*/
      std::nullopt, /*Tag*/
      std::nullopt, /*ElementType*/
      Schema::IfcTendonTypeEnum::IfcTendonType_STRAND, /*PredefinedType*/
      pStrand->GetNominalDiameter(), /*NominalDiameter*/
      pStrand->GetNominalArea(), /*CrossSectionArea*/
      std::nullopt /*SheathDiameter*/
   );

   rebar_batch.Material(material, tendon_type);
   if (options.classify)
      rebar_batch.Classify(GetClassificationReferences<Schema>(file, ElementKind::Tendon, options), tendon_type);

   // add the new definition to the project
   file.addRelatedObject<typename Schema::IfcRelDeclares>(file.getSingle<typename Schema::IfcProject>(), tendon_type);

   session.tendon_types.emplace(key, tendon_type.id());
   return tendon_type;
}

template <typename Schema> 
void CreateStrands(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const pgsPointOfInterest& poiStart, const pgsPointOfInterest& poiEnd, typename Schema::IfcBeam beam, RebarRelationshipBatch<Schema>& rebar_batch)
{
   const CSegmentKey& segmentKey(poiStart.GetSegmentKey());

   GET_IFACE2(pBroker, IBridge, pBridge);
   CComPtr<IAngle> angle_start_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metStart, &angle_start_face);
   Float64 start_face_angle;
   angle_start_face->get_Value(&start_face_angle);


   CComPtr<IAngle> angle_end_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metEnd, &angle_end_face);
   Float64 end_face_angle;
   angle_end_face->get_Value(&end_face_angle);

   Float64 segment_length = pBridge->GetSegmentPlanLength(segmentKey);
   Float64 slope = pBridge->GetSegmentSlope(segmentKey); // need slope to adjust poi (which is a plan view measure) to an along the girder distance

   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   GET_IFACE2(pBroker, IStrandGeometry, pStrandGeom);
   GET_IFACE2_NOCHECK(pBroker, IMaterials, pMaterials);

   // a segment without strands has no tendon bundle
   if (pStrandGeom->GetStrandCount(segmentKey, pgsTypes::Straight) + pStrandGeom->GetStrandCount(segmentKey, pgsTypes::Harped) + pStrandGeom->GetStrandCount(segmentKey, pgsTypes::Temporary) == 0)
      return;

   // place strands relative to the segment origin
   typename Schema::IfcLocalPlacement strand_placement;

   // every tendon bundle shares one type (its type property sets don't depend on the segment)
   auto& session = CIfcExportSession::Current();
   typename Schema::IfcElementAssemblyType tendon_assembly_type;
   if (session.tendon_bundle_type != 0)
   {
      tendon_assembly_type = file.instance_by_id(session.tendon_bundle_type).template as<typename Schema::IfcElementAssemblyType>();
   }
   else
   {
      tendon_assembly_type = file.create<typename Schema::IfcElementAssemblyType>().initialize(
         ifcopenshell::global_id(),
         {},
         std::string("Tendon Bundle"), /*Name*/
         std::nullopt, /*Description*/
         std::nullopt, /*ApplicableOccurrence*/
         std::nullopt, /*HasPropertySets*/
         std::nullopt, /*RepresentationMaps*/
         std::nullopt, /*Tag*/
         std::string("TENDON_BUNDLE"), /*ElementType*/
         Schema::IfcElementAssemblyTypeEnum::IfcElementAssemblyType_USERDEFINED /*PredefinedType*/);

      auto bundle_type_property_sets = CreateTypePropertySets<Schema>(file, ElementKind::TendonBundle, ExportContext{ pBroker, &options });
      if (!bundle_type_property_sets.empty())
         tendon_assembly_type.setHasPropertySets(bundle_type_property_sets);

      session.tendon_bundle_type = tendon_assembly_type.id();
   }

   auto tendon_assembly = file.create<typename Schema::IfcElementAssembly>().initialize(
      ifcopenshell::global_id(),
      {}, // OwnerHistory
      std::string("Strands"), // Name
      std::nullopt, // Description
      std::nullopt, // ObjectType
      file.addLocalPlacement(beam.ObjectPlacement()), // ObjectPlacement, place tendon assembly relative to the beam
      {}, // Representation
      std::nullopt, // Tag
      Schema::IfcAssemblyPlaceEnum::IfcAssemblyPlace_FACTORY, // AssemblyPlace
      std::nullopt // PredefinedType
   );


   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::TendonBundle, tendon_assembly, options);
   }

   file.addRelatedObject<typename Schema::IfcRelDefinesByType>(tendon_assembly_type, tendon_assembly); // relate the tendon assembly to its type

   // aggregate the tendon assembly with its beam
   file.addRelatedObject<typename Schema::IfcRelAggregates>(beam, tendon_assembly);

   PoiList vHP;
   pPoi->GetPointsOfInterest(segmentKey, POI_HARPINGPOINT, &vHP);

   std::array<std::string, 3> strStrandType{ "Straight","Harped","Temporary" };
   for (int i = 0; i < 3; i++)
   {
      pgsTypes::StrandType strandType = pgsTypes::StrandType(i);

      StrandIndexType nStrands = pStrandGeom->GetStrandCount(segmentKey, strandType);
      if (nStrands == 0) continue;

      const auto* pStrand = pMaterials->GetStrandMaterial(segmentKey, strandType);

      auto strand_material = GetStrandMaterial(file, pBroker, options, pStrand);


      CComPtr<IPoint2dCollection> strand_points_start, strand_points_end;
      pStrandGeom->GetStrandPositions(poiStart, strandType, &strand_points_start);
      pStrandGeom->GetStrandPositions(poiEnd, strandType, &strand_points_end);

      std::vector<CComPtr<IPoint2dCollection>> strands_at_harp_points;
      if (strandType == pgsTypes::Harped)
      {
         for (const pgsPointOfInterest& poi : vHP)
         {
            CComPtr<IPoint2dCollection> points;
            pStrandGeom->GetStrandPositions(poi, strandType, &points);
            strands_at_harp_points.push_back(points);
         }
      }

      strand_placement = (!strand_placement ? file.addLocalPlacement(beam.ObjectPlacement()) : strand_placement);
      for (StrandIndexType strandIdx = 0; strandIdx < nStrands; strandIdx++)
      {
         std::vector<typename Schema::IfcRepresentationItem> strand_representation_items; // each strand has its own representation
         std::vector<typename Schema::IfcCartesianPoint> points;

         CComPtr<IPoint2d> pntStart;
         strand_points_start->get_Item(strandIdx, &pntStart);

         Float64 X, Y, Z; // X = distance along beam, Z = vertical distance in beam section, Y = horizontal distance in beam section = Z.cross(X)
         pntStart->Location(&Y, &Z);
         Y *= -1.0;

         X = poiStart.GetDistFromStart() * sqrt(1 + slope * slope); // adjust distance along plan length to distance along girder

         auto start_offset = Y / tan(start_face_angle);
         
         X += start_offset;

         auto start_point = file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<Float64>{X, Y, Z});

         points.push_back(start_point);

         auto begin = std::begin(strands_at_harp_points);
         auto end = std::end(strands_at_harp_points);
         for (auto iter = begin; iter != end; iter++)
         {
            auto harp_points(*iter);
            CComPtr<IPoint2d> point;
            harp_points->get_Item(strandIdx, &point);

            auto i = std::distance(begin, iter);
            const pgsPointOfInterest& poiHP = vHP[i];

            point->Location(&Y, &Z);
            Y *= -1.0;

            X = poiHP.GetDistFromStart() * sqrt(1 + slope * slope);
            auto hp = file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<Float64>{X, Y, Z});
            points.push_back(hp);

            if (iter == begin)
            {
               // if this is the first harp point, the strand elevation at the start face of the beam
               // needs to be adjusted for the start_offset distance.
               auto dx = X - (start_point.Coordinates()[0] - start_offset);
               auto dz = Z - start_point.Coordinates()[2];
               auto harped_strand_slope = dz / dx;
               auto start_point_coords = start_point.Coordinates();
               start_point_coords[2] += start_offset * harped_strand_slope;
               start_point.setCoordinates(start_point_coords);
            }
         }

         CComPtr<IPoint2d> pntEnd;
         strand_points_end->get_Item(strandIdx, &pntEnd);

         pntEnd->Location(&Y, &Z);
         Y *= -1.0;

         X = poiEnd.GetDistFromStart() * sqrt(1 + slope * slope);
         auto end_offset = Y / tan(end_face_angle);
         X += end_offset;

         if (strandType == pgsTypes::Harped)
         {
            auto last_point = points.back();
            auto dx = (X - end_offset) - last_point.Coordinates()[0];
            auto dz = Z - last_point.Coordinates()[2];
            auto harped_strand_slope = dz / dx;
            Z += end_offset * harped_strand_slope;
         }

         auto end_point = file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<Float64>{X, Y, Z});
         points.push_back(end_point);

         auto directrix = file.create<typename Schema::IfcPolyline>().initialize(points);


         // NOTE: IfcSweptDiskSolid is not part of AbV.
         auto swept_disk_solid = file.create<typename Schema::IfcSweptDiskSolid>().initialize(directrix, pStrand->GetNominalDiameter() / 2, std::nullopt, std::nullopt, std::nullopt);

         strand_representation_items.push_back(swept_disk_solid);

         auto geometric_representation_context = file.getRepresentationContext(std::string("Model")); // creates the representation context if it doesn't already exist
         CHECK(geometric_representation_context);
         auto strand_shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(geometric_representation_context, std::string("Body"), std::string("AdvancedSweptSolid"), strand_representation_items);
         StyleShapeRepresentation<Schema>(file, strand_shape_representation, GetSurfaceStyle<Schema>(file, "Strand", STRAND_FILL_COLOR));
         std::vector<typename Schema::IfcRepresentation> strand_shape_representation_list;
         strand_shape_representation_list.push_back(strand_shape_representation);
         auto strand_product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, strand_shape_representation_list);

         std::ostringstream os;
         os << strStrandType[strandType] << ":" << strandIdx + 1;
         auto strand = file.create<typename Schema::IfcTendon>().initialize(ifcopenshell::global_id(), {}, os.str(), std::nullopt, std::nullopt, strand_placement, strand_product_definition_shape, std::nullopt, std::nullopt,
            std::nullopt, /*Schema::IfcTendonTypeEnum::IfcTendonType_STRAND,*/ // per 4.1.3.2, this must not be used unless PredefinedType at the ObjectType level is set to NOTDEFINED
            std::nullopt, /*pStrand->GetNominalDiameter() depreciated*/
            std::nullopt, /*pStrand->GetNominalArea() depreciated*/
            pStrandGeom->GetPjack(segmentKey, strandType) / nStrands, // TensionForce is this strand's force; Pjack is for all strands of the type
            pStrandGeom->GetJackingStress(segmentKey, strandType),
            std::nullopt, std::nullopt, std::nullopt);


         rebar_batch.Aggregate(tendon_assembly, strand); // aggregate the strand to the tendon assembly

         // the strand's type (with its material, classification, and type property sets, e.g. usBrPset_TendonDebonding)
         // and its own property sets from the mapping table (e.g. Pset_ElementComponentCommon)
         ExportContext strand_context{ pBroker, &options };
         strand_context.segment = segmentKey;
         strand_context.strand = pStrand;
         strand_context.strand_type = strandType;
         strand_context.strand_index = strandIdx;
         rebar_batch.Type(GetTendonType<Schema>(file, options, strand_context, strand_material, rebar_batch), strand);
         WritePropertySets<Schema>(file, ElementKind::Tendon, strand, strand_context);

      }
   }
}

template <typename Schema>
void CreateLongitudinalRebars(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const pgsPointOfInterest& poiStart, const pgsPointOfInterest& poiEnd, typename Schema::IfcMaterial material,typename Schema::IfcElementAssembly rebar_assembly, RebarRelationshipBatch<Schema>& rebar_batch)
{
   USES_CONVERSION;

   const CSegmentKey& segmentKey(poiStart.GetSegmentKey());

   GET_IFACE2(pBroker, IBridge, pBridge);
   CComPtr<IAngle> angle_start_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metStart, &angle_start_face);
   Float64 start_face_angle;
   angle_start_face->get_Value(&start_face_angle);


   CComPtr<IAngle> angle_end_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metEnd, &angle_end_face);
   Float64 end_face_angle;
   angle_end_face->get_Value(&end_face_angle);

   Float64 segment_length = pBridge->GetSegmentPlanLength(segmentKey); // length along grade
   Float64 slope = pBridge->GetSegmentSlope(segmentKey); // need slope to adjust bar start/end distance (which is a plan view measure) to an along the girder distance

   GET_IFACE2(pBroker, ILongitudinalRebar, pLongRebar);
   const CLongitudinalRebarData* pLRD = pLongRebar->GetSegmentLongitudinalRebarData(segmentKey);

   GET_IFACE2(pBroker, ILongRebarGeometry, pLongRebarGeom);
   CComPtr<IRebarLayout> rebar_layout;
   pLongRebarGeom->GetRebarLayout(segmentKey, &rebar_layout);

   IndexType nRebars;
   rebar_layout->get_Count(&nRebars);

   if (nRebars == 0)
      return;

   double cover = WBFL::Units::ConvertToSysUnits(1.0, WBFL::Units::Measure::Inch);

   // place rebar relative to the segment origin
   auto segment_origin = file.addLocalPlacement(rebar_assembly.ObjectPlacement());

   CComPtr<IEnumRebarLayoutItems> enum_items;
   rebar_layout->get__EnumRebarLayoutItems(&enum_items);

   IndexType layout_item_idx = 0;
   CComPtr<IRebarLayoutItem> rebar_layout_item;
   while (enum_items->Next(1, &rebar_layout_item, nullptr) != S_FALSE)
   {
      Float64 start, centerline_bar_length;
      rebar_layout_item->get_Start(&start);
      rebar_layout_item->get_Length(&centerline_bar_length); // length of the bar measured along CL Girder

      start *= sqrt(1 + slope * slope);
      centerline_bar_length *= sqrt(1 + slope * slope);

      CComPtr<IEnumRebarPatterns> enum_patterns;
      rebar_layout_item->get__EnumRebarPatterns(&enum_patterns);
      CComPtr<IRebarPattern> rebar_pattern;
      while (enum_patterns->Next(1, &rebar_pattern, nullptr) != S_FALSE)
      {
         CComPtr<IRebar> rb;
         rebar_pattern->get_Rebar(&rb);

         CComBSTR bar_name;
         rb->get_Name(&bar_name);
         WBFL::Materials::Rebar::Size bar_size = WBFL::LRFD::RebarPool::GetBarSize(OLE2CT(bar_name));
         const auto* pRebar = WBFL::LRFD::RebarPool::GetInstance()->FindRebar(pLRD->BarType, pLRD->BarGrade, bar_size);
         std::string size_label(T2A(WBFL::LRFD::RebarPool::GetBarSize(bar_size).c_str()));

         IndexType nBars;
         rebar_pattern->get_Count(&nBars);

         // the face the row is referenced to
         FaceType face = ftTopFace;
         if (CComQIPtr<IRebarRowFacePattern> face_pattern(rebar_pattern); face_pattern)
            face_pattern->get_Face(&face);

         std::vector<PlacedBar<Schema>> bars;
         for (IndexType barIdx = 0; barIdx < nBars; barIdx++)
         {
            CComPtr<IPoint2d> p1;
            rebar_pattern->get_Location(0.0, barIdx, &p1);

            Float64 X, Y, Z;
            p1->Location(&Y, &Z);
            // p1.X = horizontal from CL beam, p1.Y is distance from top of beam
            // p1.X = -Y in IFC beam coordinates
            // p1.Y = Z in IFC beam coordinates
            Y *= -1.0;

            // X is distance along CL beam in IFC beam coordinates
            X = start;

            Float64 start_offset = 0.0;
            Float64 end_offset = 0.0;
            Float64 end_cover = 0.0;

            if (IsEqual(segment_length, centerline_bar_length))
            {
               // Bar runs full length of segment so adjust it's length based on rebar offset from CL of beam and skews
               // No adjustments are made for partial length bars
               // TODO: will need to update this and adjust for partial length bars that are tied to the end faces of the beam

               // adjust start position based on girder start face skew
               start_offset = Y / tan(start_face_angle);
               X += start_offset;

               // length adjustment based on girder end face skew
               end_offset = Y / tan(end_face_angle);

               // The bar is actually 2*cover shorter and starts "cover" in from the end face
               // the rebar modeling doesn't account for that, so we do it here
               end_cover = cover;
               X += end_cover;
            }

            // a partial length bar is where the rebar model has it
            Float64 actual_bar_length = -start_offset + centerline_bar_length + end_offset - 2*end_cover;

            BarDefinition bar;
            bar.name = "Girder_Longitudinal_Bar_" + size_label;
#pragma Reminder("WORKING HERE - Reinforcing - Top Longitudinal Bars have Mark G4 and bottom have Mark G8 - we need two different IfcReinforcingBarType")
            bar.mark = "G8";
            bar.rebar = pRebar;
            bar.path = BarPath::Straight({ 0.0, 0.0, 0.0 }, { actual_bar_length, 0.0, 0.0 });
            bar.element = "BEAM";
            bar.use = "HORIZONTAL";
            bar.position = (face == ftBottomFace ? "BOTTOM" : "TOP");
            bar.cover_top = bar.cover_side = bar.cover_bottom = bar.cover_end = cover;
            bar.shape_code = "STRAIGHT";
            bar.bend_radius = gs_InsideBendRadius;
            bar.shape_dimensions = { { "DimensionB", actual_bar_length } };

            auto rebar_type = GetBarType<Schema>(file, pBroker, options, bar, Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_MAIN, material, rebar_batch);

            std::ostringstream os;
            os << "Row " << (layout_item_idx + 1) << " Bar " << (barIdx + 1) << " " << size_label;
            bars.push_back({ rebar_type, MapBarType<Schema>(file, rebar_type, { X, Y, Z }, { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 }), os.str() });
         } // next bar

         std::ostringstream os;
         os << "Row " << (layout_item_idx + 1) << " " << size_label;
         WriteBars<Schema>(file, options, segment_origin, rebar_assembly, rebar_batch, bars, os.str());

         rebar_pattern.Release();
      }
      rebar_layout_item.Release();
      layout_item_idx++;
   }
}

template <typename Schema>
void CreateStirrups(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CSegmentKey& segmentKey, typename Schema::IfcMaterial material, typename Schema::IfcElementAssembly rebar_assembly, RebarRelationshipBatch<Schema>& rebar_batch)
{
   // WORKING HERE - The idea is to check to see if the beam is of the IBeam family, otherwise, don't model stirrups (Already doing this step in the calling function)
   // For I-beams, start with WSDOT G2 bars, then change to G1 bars (but there are 2 bars, not 1)... then add the G3 bar in the top flange
   // This is just an experiment for how to model stirrups and a rebar cage.
   // When this is re-built as an extension agent, bar shape will be an input as part of the girder definition
   //
   // Each bar is described by its centerline path (see BarShape.h). Bars that aren't normal to the girder axis
   // (splayed at skewed ends) have their path scaled across the girder, so their types, lengths, and masses are
   // those of the actual bars.
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridge, pBridge);
   CComPtr<IAngle> angle_start_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metStart, &angle_start_face);
   Float64 start_face_angle;
   angle_start_face->get_Value(&start_face_angle);

   CComPtr<IAngle> angle_end_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metEnd, &angle_end_face);
   Float64 end_face_angle;
   angle_end_face->get_Value(&end_face_angle);

   Float64 cover = WBFL::Units::ConvertToSysUnits(1.0, WBFL::Units::Measure::Inch);

   auto segment_origin = file.addLocalPlacement(rebar_assembly.ObjectPlacement());

   // Assume the beam is constant depth
   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   auto poiStart = pPoi->GetPointOfInterest(segmentKey, 0.0);

   GET_IFACE2(pBroker, IMaterials, pMaterials);
   WBFL::Materials::Rebar::Type bar_type;
   WBFL::Materials::Rebar::Grade bar_grade;
   pMaterials->GetSegmentTransverseRebarMaterial(segmentKey, &bar_type, &bar_grade);

   GET_IFACE2(pBroker, IGirder, pGirder);
   Float64 wbf = pGirder->GetBottomFlangeWidth(poiStart, 0);
   Float64 hbf = pGirder->GetBottomFlangeThickness(poiStart, 0) - WBFL::Units::ConvertToSysUnits(4.5, WBFL::Units::Measure::Inch);
   Float64 wtf = pGirder->GetTopFlangeWidth(poiStart);

   // G3 #5 top bars (this is a dummy bar only for WSDOT girders), normal to the girder axis
   const auto* pG3Rebar = WBFL::LRFD::RebarPool::GetInstance()->FindRebar(bar_type, bar_grade, WBFL::Materials::Rebar::Size::bs5);
   Float64 g3_bar_length = wtf - 2 * cover;
   auto g3_bar = [&](Float64 scaleY)
      {
         BarDefinition bar;
         bar.name = "G3 Top Bars";
         bar.mark = "G3";
         bar.rebar = pG3Rebar;
         bar.path = BarPath::Straight({ 0., -g3_bar_length / 2, 0. }, { 0., g3_bar_length / 2, 0. }).Scaled(1.0, scaleY, 1.0);
         bar.element = "BEAM";
         bar.use = "TRANSVERSE";
         bar.position = "TOP";
         bar.cover_top = bar.cover_side = bar.cover_bottom = bar.cover_end = cover;
         bar.shape_code = "STRAIGHT";
         bar.bend_radius = gs_InsideBendRadius;
         bar.shape_dimensions = { { "DimensionB", scaleY * g3_bar_length } };
         return bar;
      };

   // G9 bottom confinement bars, in the zones that have confinement bars (CShearZoneData2::ConfinementBarSize), at their size
   auto g9_bar = [&](const WBFL::Materials::Rebar* pConfinementRebar, Float64 scaleY)
      {
         // This is a totally hard coded G9 bar without curves - need to update this later
         BarPath path;
         auto p1 = path.AddPoint({ 0.0, (wbf - 2 * cover) / 2, 0.0 });
         auto p2 = path.AddPoint({ 0.0, (wbf - 2 * cover) / 2, hbf - 2 * cover });
         auto p3 = path.AddPoint({ 0.0, 0.0, WBFL::Units::ConvertToSysUnits(9.125, WBFL::Units::Measure::Inch) }); // no way to get height of bottom bulb, this is WSDOT's G9 bar dimension
         auto p4 = path.AddPoint({ 0.0, -(wbf - 2 * cover) / 2, hbf - 2 * cover });
         auto p5 = path.AddPoint({ 0.0, -(wbf - 2 * cover) / 2, 0.0 });
         path.AddLine(p1, p2);
         path.AddLine(p2, p3);
         path.AddLine(p3, p4);
         path.AddLine(p4, p5);

         BarDefinition bar;
         bar.name = "G9 Bottom Confinement Bars";
         bar.mark = "G9";
         bar.rebar = pConfinementRebar;
         bar.path = path.Scaled(1.0, scaleY, 1.0);
         bar.element = "BEAM";
         bar.use = "TIE";
         bar.position = "BOTTOM";
         bar.cover_top = bar.cover_side = bar.cover_bottom = bar.cover_end = cover;

         // ACI/CRSI Bend Dimensions
         // Type 14
         Float64 A = hbf - 2 * cover;
         Float64 H = WBFL::Units::ConvertToSysUnits(6.125, WBFL::Units::Measure::Inch);
         Float64 O = scaleY * (wbf - 2 * cover);
         Float64 E = A;
         Float64 B = sqrt(pow(O / 2., 2.) + pow(H, 2.));
         Float64 D = B;
         bar.shape_code = "14";
         bar.bend_radius = getMinBendRadius(pConfinementRebar, true);
         bar.shape_dimensions = { { "DimensionA", A}, {"DimensionB", B}, {"DimensionD", D}, {"DimensionE", E}, {"DimensionH", H}, {"DimensionO", O} };
         return bar;
      };

   // G10 bottom confinement bars, with the G9 bars
   auto g10_bar = [&](const WBFL::Materials::Rebar* pConfinementRebar, Float64 scaleY)
      {
         auto db = pConfinementRebar->GetNominalDimension();

         auto three_inch = WBFL::Units::ConvertToSysUnits(3.0, WBFL::Units::Measure::Inch);
         Float64 r = 4.5 * db;
         Float64 h = three_inch - 5. * db;
         Float64 d = 0.5 * (wbf - 2 * cover - db - 2 * r);
         Float64 delta = PI_OVER_2;

         BarPath path;
         auto p1 = path.AddPoint({ 0., (d + r), h + r });
         auto p2 = path.AddPoint({ 0., (d + r), r });
         auto p3 = path.AddPoint({ 0., (d + r * sin(delta / 2)), r * cos(delta / 2) });
         auto p4 = path.AddPoint({ 0., d, 0.0 });
         auto p5 = path.AddPoint({ 0., -d, 0.0 });
         auto p6 = path.AddPoint({ 0., -(d + r * sin(delta / 2)), r * cos(delta / 2) });
         auto p7 = path.AddPoint({ 0., -(d + r), r });
         auto p8 = path.AddPoint({ 0., -(d + r), h + r });
         path.AddLine(p1, p2);
         path.AddArc(p2, p3, p4);
         path.AddLine(p4, p5);
         path.AddArc(p5, p6, p7);
         path.AddLine(p7, p8);

         BarDefinition bar;
         bar.name = "G10 Bottom Confinement Bars";
         bar.mark = "G10";
         bar.rebar = pConfinementRebar;
         bar.path = path.Scaled(1.0, scaleY, 1.0);
         bar.element = "BEAM";
         bar.use = "TIE";
         bar.position = "BOTTOM";
         bar.cover_top = bar.cover_side = bar.cover_bottom = bar.cover_end = cover;

         // ACI/CRSI Bend Dimensions
         // Type 17
         bar.shape_code = "17";
         bar.bend_radius = getMinBendRadius(pConfinementRebar, true);
         bar.shape_dimensions = { { "DimensionB", three_inch}, {"DimensionC", scaleY * (2 * d + db)}, {"DimensionD", three_inch} };
         return bar;
      };

   // Get some basic geometry for G2 stirrups
   Float64 Hg = pGirder->GetHeight(poiStart);
   Float64 t = pGirder->GetWebThickness(poiStart, 0);

   Float64 Lg = pBridge->GetSegmentPlanLength(segmentKey);
   Float64 A = pBridge->GetSlabOffset(segmentKey, pgsTypes::metStart);
   Float64 H1 = Hg + A + WBFL::Units::ConvertToSysUnits(3.0, WBFL::Units::Measure::Inch); // H1 = Hg + "A" + 3", per Std Drawing "WF GIRDER DETAILS 4 OF 5"

   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   auto beam_type_name = (options.model_elements == CIfcExportOptions::ModelElements::GirderOnly ? pIBridgeDesc->GetGirder(options.girderKey)->GetGirderName() : pIBridgeDesc->GetGirder(segmentKey)->GetGirderName());

   // G2 stirrups. They're a function of the girder height, so each girder type has its own
   auto g2_bar = [&](const WBFL::Materials::Rebar* pRebar, Float64 scaleY)
      {
         Float64 db = pRebar->GetNominalDimension();
         Float64 dl = Hg - cover - db / 2; // distance from top of beam to center of hair-pin bend
         Float64 du = H1 - dl; // distance from top of beam upwards to the end of the bar
         Float64 dx = t / 2 - cover - db / 2; // horizontal distance from CL Beam to CL bar (this is basically the bend radius)

         // X = longitudinal axis of beam (use 0.0 for start face of beam)
         // Y = horizontal distance relative to start face of beam, positive values to the left
         // Z = vertical elevation. From PGSuper, elevation is 0.0 at top of beam
         BarPath path;
         auto p1 = path.AddPoint({ 0.0, dx, du }); // top left of bar
         auto p2 = path.AddPoint({ 0.0, dx, -(dl - dx) }); // left side of bar at start of bend
         auto p3 = path.AddPoint({ 0.0, 0.0, -dl }); // low point at center of hair-pin bend
         auto p4 = path.AddPoint({ 0.0, -dx, -(dl - dx) }); // right side of bar at end of bend
         auto p5 = path.AddPoint({ 0.0, -dx, du }); // top right of bar
         path.AddLine(p1, p2);
         path.AddArc(p2, p3, p4);
         path.AddLine(p4, p5);

         BarDefinition bar;
         bar.name = "G2 bars - " + std::string(T2A(beam_type_name));
         bar.mark = "G2";
         bar.rebar = pRebar;
         bar.path = path.Scaled(1.0, scaleY, 1.0);
         bar.element = "BEAM";
         bar.use = "STIRRUP";
         bar.position = "CENTER";
         bar.cover_side = bar.cover_bottom = bar.cover_end = cover;

         // ACI/CRSI Bend Dimensions
         // Type S11
         bar.shape_code = "S11";
         bar.bend_radius = gs_InsideBendRadius;
         bar.shape_dimensions = { { "DimensionB", M_PI * scaleY * dx + 2 * (dl + du)}, {"DimensionH", H1}, {"DimensionO", scaleY * (dx + db)} }; // B = total centerline length of bar
         return bar;
      };

   // Interpolation function of bar angle relative to CL beam.
   // This can be any function, but for now, we hard code it to look like
   // the splay layout on the WSDOT WF Girder 4 of 5 Details sheet
   // except that the length of Zone 1 is taken to be wtf/tan(angle)/2
   // and the length of Zone 2 is taken to be 10 ft. These parameters
   // can be updated in the future based on the stirrup zone layouts
   auto fn_bar_angle = [start_face_angle,
      end_face_angle,
      Lstart = std::max(wtf, wbf) / fabs(tan(start_face_angle)) / 2,
      Lsplay = WBFL::Units::ConvertToSysUnits(10.0, WBFL::Units::Measure::Feet),
      Lend = std::max(wtf, wbf) / fabs(tan(end_face_angle)) / 2,
      Lg](Float64 x)->Float64 {
      if (x < Lstart)
         return start_face_angle;
      else if (x < Lstart + Lsplay)
         return std::lerp(start_face_angle, PI_OVER_2, (x - Lstart) / Lsplay);
      else if (Lg - Lend - Lsplay < x && x < Lg - Lend)
         return std::lerp(PI_OVER_2, end_face_angle, (x - (Lg - Lsplay - Lend)) / Lsplay);
      else if (Lg - Lend < x)
         return end_face_angle;
      else
         return PI_OVER_2;
      };

   GET_IFACE2(pBroker, IStirrupGeometry, pStirrupGeometry);
   ZoneIndexType nZones = pStirrupGeometry->GetPrimaryZoneCount(segmentKey);

   GET_IFACE2(pBroker, IShear, pShear);
   bool bSymmetric = pShear->GetSegmentShearData(segmentKey)->bAreZonesSymmetrical;
   Float64 Ls = pBridge->GetSegmentLength(segmentKey); // the zone bounds are along the segment

   for (ZoneIndexType zoneIdx = 0; zoneIdx < nZones; zoneIdx++)
   {
      Float64 start, end;
      pStirrupGeometry->GetPrimaryZoneBounds(segmentKey, zoneIdx, &start, &end);

      WBFL::Materials::Rebar::Size bar_size;
      Float64 nLegs, spacing;
      pStirrupGeometry->GetPrimaryVertStirrupBarInfo(segmentKey, zoneIdx, &bar_size, &nLegs, &spacing);
      if (bar_size == WBFL::Materials::Rebar::Size::bsNone || spacing <= 0)
         continue; // a zone without stirrups (e.g. the girder of a new library entry, which has no reinforcement)

      const auto* pRebar = WBFL::LRFD::RebarPool::GetInstance()->FindRebar(bar_type, bar_grade, bar_size);
      if (!pRebar)
         continue;

      // confinement bars at the stirrups of the zone, if it has them
      auto confinement_size = pStirrupGeometry->GetPrimaryConfinementBarSize(segmentKey, zoneIdx);
      const auto* pConfinementRebar = (confinement_size == WBFL::Materials::Rebar::Size::bsNone ? nullptr : WBFL::LRFD::RebarPool::GetInstance()->FindRebar(bar_type, bar_grade, confinement_size));
      Float64 db = pRebar->GetNominalDimension();

      // The stirrups are at the ends of the zone's spaces, measured from the girder's start. With symmetric zones the second
      // half mirrors the first: a zone there is measured from the girder's end, and the zone over midspan from both ends,
      // with a stirrup at midspan if the space left at the center is wider than the spacing
      std::vector<Float64> positions;
      IndexType nSpaces = (IndexType)floor((end - start) / spacing + 1.0e-6);
      if (bSymmetric && IsLE(Ls / 2, start))
      {
         for (IndexType i = 1; i <= nSpaces; i++)
            positions.push_back(end - i * spacing);
      }
      else if (bSymmetric && IsLT(Ls / 2, end))
      {
         Float64 last = start;
         for (Float64 x = start + spacing; IsLE(x, Ls / 2); x += spacing)
         {
            positions.push_back(x);
            if (!IsEqual(x, Ls - x))
               positions.push_back(Ls - x);
            last = x;
         }
         if (IsLT(spacing, Ls - 2 * last))
            positions.push_back(Ls / 2);
      }
      else
      {
         for (IndexType i = 1; i <= nSpaces; i++)
            positions.push_back(start + i * spacing);
      }
      std::sort(positions.begin(), positions.end());

      std::vector<PlacedBar<Schema>> g2_bars, g3_bars, g9_bars, g10_bars;
      for (IndexType barIdx = 0; barIdx < positions.size(); barIdx++)
      {
         Float64 offset = positions[barIdx];
         Float64 sign = (offset < Lg / 2.0 ? 1.0 : -1.0);
         Float64 bar_angle = fn_bar_angle(offset); // angle of bar in plan view, measured from horizontal
         std::array<double, 3> X_direction{ sin(bar_angle), -cos(bar_angle), 0.0 };
         std::array<double, 3> Y_direction{ cos(bar_angle), sin(bar_angle), 0.0 };
         Float64 scaleY = fabs(1 / sin(bar_angle)); // bars across a skewed girder are longer

         auto place = [&](std::vector<PlacedBar<Schema>>& bars, const BarDefinition& bar, typename Schema::IfcReinforcingBarTypeEnum::Value predefined_type, const std::array<double, 3>& origin, const std::string& name)
            {
               auto rebar_type = GetBarType<Schema>(file, pBroker, options, bar, predefined_type, material, rebar_batch);
               std::ostringstream os;
               os << "Zone " << LABEL_STIRRUP_ZONE(zoneIdx) << " " << name << " " << (barIdx + 1);
               bars.push_back({ rebar_type, MapBarType<Schema>(file, rebar_type, origin, X_direction, Y_direction), os.str() });
            };

         place(g2_bars, g2_bar(pRebar, scaleY), Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_SHEAR, { offset, 0., -cover }, "Stirrup");

         // G3 and G2 bars can't have the same offset, otherwise they will conflict with each other
         // Offset the G3 bars 1-db towards the center of the beam (+1 db in left half, and -1 db in right half)
         // There really isn't a good predefined type for the G3 bars. This is the main reinforcement to resist transverse bending moment in the top flange
         place(g3_bars, g3_bar(scaleY), Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_MAIN, { offset + sign * db, 0., -cover }, "Top Bar");
         if (pConfinementRebar)
         {
            place(g9_bars, g9_bar(pConfinementRebar, scaleY), Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_RING, { offset + sign * db, 0., -(Hg - cover/* - db#3*/) }, "G9 Bottom Confinement Bar");
            place(g10_bars, g10_bar(pConfinementRebar, scaleY), Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_RING, { offset + sign * db, 0., -(Hg - cover/* - db#3*/) }, "G10 Bottom Confinement Bar");
         }
      } // next bar

      std::string zone = "Zone " + std::to_string(LABEL_STIRRUP_ZONE(zoneIdx));
      WriteBars<Schema>(file, options, segment_origin, rebar_assembly, rebar_batch, g2_bars, zone + " Stirrups");
      WriteBars<Schema>(file, options, segment_origin, rebar_assembly, rebar_batch, g3_bars, zone + " Top Bars");
      WriteBars<Schema>(file, options, segment_origin, rebar_assembly, rebar_batch, g9_bars, zone + " G9 Bottom Confinement Bars");
      WriteBars<Schema>(file, options, segment_origin, rebar_assembly, rebar_batch, g10_bars, zone + " G10 Bottom Confinement Bars");
   }
}

template <typename Schema>
void GirderSegment_SectionedSolidHorizontal(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker,const CSegmentKey& segmentKey,const PoiList& vPoi,std::function<Float64(Float64)>fn_cut_angle, typename Schema::IfcBeam segment, const CIfcExportOptions& options, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   GET_IFACE2(pBroker, IBridge, pBridge);
   Float64 Lg = pBridge->GetSegmentPlanLength(segmentKey);
   std::vector<typename Schema::IfcCartesianPoint> girder_line_points;
   girder_line_points.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize({ 0,0,0 }));
   girder_line_points.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize({ Lg,0,0 })); // due East from origin, length is plan length, not basic segment length
   auto girder_line = file.create<typename Schema::IfcPolyline>().initialize(girder_line_points);


   std::vector<typename Schema::IfcProfileDef> cross_sections;

   std::vector<typename Schema::IfcRepresentationItem> representation_items;
   GET_IFACE2(pBroker, IShapes, pShapes);

   std::vector<typename Schema::IfcAxis2PlacementLinear> cross_section_positions;

   GET_IFACE2(pBroker, IIntervals, pIntervals);
   IntervalIndexType intervalIdx = pIntervals->GetErectSegmentInterval(segmentKey);

   Float64 slope = pBridge->GetSegmentSlope(segmentKey);

   for (const pgsPointOfInterest& poi : vPoi)
   {
      auto cut_angle = fn_cut_angle(poi.GetDistFromStart());
      auto girder_profile = CreateSectionProfile<Schema>(file, pShapes, poi, intervalIdx, options, cut_angle);
      cross_sections.push_back(girder_profile);

      Float64 x = poi.GetDistFromStart() * sqrt(1 + slope * slope); // adjust distance along plan length to distance along girder
      auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(x), std::nullopt, std::nullopt, std::nullopt, girder_line);

      // contrary to the IFC documentation, the RefDirection is normal to the plane of the cross section (at least that is how many of implemented it)

      WBFL::Geometry::Vector3d up(options.batter_ends ? slope : 0, 0, 1); // along the length of the girder
      up.Normalize();

      auto rd = file.create<typename Schema::IfcDirection>().initialize({ sin(cut_angle),-cos(cut_angle),0.0 }); // normal to the plane of the cross section
      auto axis = file.create<typename Schema::IfcDirection>().initialize({ up.X(),up.Y(),up.Z() }); // up
      auto lp = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde, axis, rd);

      cross_section_positions.push_back(lp);
   }

   auto sectioned_solid = file.create<typename Schema::IfcSectionedSolidHorizontal>().initialize(girder_line, cross_sections, cross_section_positions);
   representation_items.push_back(sectioned_solid);

   std::vector<typename Schema::IfcRepresentation> shape_representation_list;
   auto shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("AdvancedSweptSolid"), representation_items);
   shape_representation_list.push_back(shape_representation);
   StyleShapeRepresentation<Schema>(file, shape_representation, GetSurfaceStyle<Schema>(file, "Girder", SEGMENT_FILL_COLOR));
   auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);
   segment.setRepresentation(product_definition_shape);
}

std::pair<IndexType,std::vector<std::vector<double>>> generate_point_list(std::shared_ptr<WBFL::EAF::Broker> pBroker, const CSegmentKey& segmentKey, const PoiList& vPoi, std::function<Float64(Float64)>fn_cut_angle)
{
   std::vector<std::vector<double>> point_list;
   IndexType nPointsPerProfile = 0;

   GET_IFACE2(pBroker, IIntervals, pIntervals);
   auto intervalIdx = pIntervals->GetPrestressReleaseInterval(segmentKey);

   GET_IFACE2(pBroker, IBridge, pBridge);
   Float64 slope = pBridge->GetSegmentSlope(segmentKey);

   GET_IFACE2(pBroker, IShapes, pShapes);
   
   for (const pgsPointOfInterest& poi : vPoi)
   {
      auto z = poi.GetDistFromStart() * sqrt(1 + slope * slope);  // adjust distance along plan length to distance along girder

      CComPtr<IShape> shape;
      pShapes->GetSegmentShape(intervalIdx, poi, false, pgsTypes::scGirder, &shape);

      CComPtr<IPoint2dCollection> shape_points;
      shape->get_PolyPoints(&shape_points);

      IndexType nPoints;
      shape_points->get_Count(&nPoints);

      CComPtr<IPoint2d> p0, pn;
      shape_points->get_Item(0, &p0);
      shape_points->get_Item(nPoints - 1, &pn);
      Float64 dist;
      p0->DistanceEx(pn, &dist);
      if (IsZero(dist))
         nPoints--; // profile is closed so skip the last point

      nPointsPerProfile = nPoints;

      for (auto i = 0; i < nPoints; i++)
      {
         CComPtr<IPoint2d> pnt;
         shape_points->get_Item(i, &pnt);

         Float64 x, y;
         pnt->Location(&x, &y);

         // the polygonal face set points are in global X,Y,Z
         // Distance along beam (z) = Global X
         // Vertical Beam Dimension (y) = Global Z
         // Horizontal Beam Dimension (x) = Global Y (negative x because of difference in PGSuper coordinates and IFC global coordinates)
#pragma Reminder("WORKING HERE - polygons - need to skew adjust the local x coordinate")
         point_list.push_back({z, -x, y});
      }
   }

   return { nPointsPerProfile,point_list };
}

std::vector<std::vector<int>> build_faces(IndexType nPointsPerProfile, const std::vector<std::vector<double>>& vPoints)
{
   // outer face vertices must connect counter-clockwise when seen from the outside
   auto nSideFaces = nPointsPerProfile - 1;

   std::vector<std::vector<int>> face_indices;
   auto get_point_index = [nPointsPerProfile](IndexType profileIdx, IndexType pntIdx)->int {return int(profileIdx * nPointsPerProfile + pntIdx) + 1; };
   auto nProfiles = vPoints.size() / nPointsPerProfile;
   for (auto profileIdx = 0; profileIdx < nProfiles - 1; profileIdx++)
   {
      for (auto profilePointIdx = 0; profilePointIdx < nSideFaces; profilePointIdx++)
      {
         auto idx0 = get_point_index(profileIdx, profilePointIdx + 1);
         auto idx1 = get_point_index(profileIdx, profilePointIdx);
         auto idx2 = get_point_index(profileIdx + 1, profilePointIdx);
         auto idx3 = get_point_index(profileIdx + 1, profilePointIdx + 1);
         face_indices.push_back({ idx0,idx1,idx2,idx3 });
      }

      // last face on perimeter of girder
      auto idx0 = get_point_index(profileIdx, 0);
      auto idx1 = get_point_index(profileIdx, nSideFaces);
      auto idx2 = get_point_index(profileIdx + 1, nSideFaces);
      auto idx3 = get_point_index(profileIdx + 1, 0);
      face_indices.push_back({ idx0,idx1,idx2,idx3 });
   }

   // start face
   std::vector<int> start_point_indices;
   for (auto profilePointIdx = 0; profilePointIdx < nPointsPerProfile; profilePointIdx++)
   {
      start_point_indices.push_back(get_point_index(0, profilePointIdx));
   }
   face_indices.push_back(start_point_indices);


   // end face
   std::vector<int> end_point_indices;
   for (auto profilePointIdx = nSideFaces; profilePointIdx != INVALID_INDEX; profilePointIdx--)
   {
      end_point_indices.push_back(get_point_index(nProfiles-1, profilePointIdx));
   }
   face_indices.push_back(end_point_indices);

   return face_indices;
}

template <typename Schema>
void GirderSegment_PolygonalFaceSet(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CSegmentKey& segmentKey, const PoiList& vPoi, std::function<Float64(Float64)>fn_cut_angle, typename Schema::IfcBeam segment, const CIfcExportOptions& options, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   auto [nPointsPerProfile, point_list] = generate_point_list(pBroker,segmentKey,vPoi,fn_cut_angle);
   auto coordinates = file.create<typename Schema::IfcCartesianPointList3D>().initialize(point_list, std::nullopt);
   auto face_indices_list = build_faces(nPointsPerProfile, point_list);

   std::vector<typename Schema::IfcIndexedPolygonalFace> faces;
   for (auto& face_indices : face_indices_list)
   {
      std::vector<int64_t> indices(face_indices.begin(), face_indices.end());
      auto face = file.create<typename Schema::IfcIndexedPolygonalFace>().initialize(indices);
      faces.push_back(face);
   }

   auto faceset = file.create<typename Schema::IfcPolygonalFaceSet>().initialize(coordinates,true,faces,std::nullopt);

   std::vector<typename Schema::IfcRepresentationItem> representation_items;
   representation_items.push_back(faceset);

   std::vector<typename Schema::IfcRepresentation> shape_representation_list;
   auto shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("Tessellation"), representation_items);
   shape_representation_list.push_back(shape_representation);
   StyleShapeRepresentation<Schema>(file, shape_representation, GetSurfaceStyle<Schema>(file, "Girder", SEGMENT_FILL_COLOR));
   auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);
   segment.setRepresentation(product_definition_shape);
}

template <typename Schema>
void GirderSegment_FacetedBrep(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CSegmentKey& segmentKey, const PoiList& vPoi, std::function<Float64(Float64)>fn_cut_angle, typename Schema::IfcBeam segment, const CIfcExportOptions& options, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   auto [nPointsPerProfile, point_list] = generate_point_list(pBroker, segmentKey, vPoi, fn_cut_angle);
   auto face_indices_list = build_faces(nPointsPerProfile, point_list);

   std::vector<typename Schema::IfcFace> faces;
   for (auto& face_indices : face_indices_list)
   {
      // create IfcPolyLoop with each point being point_list[face_indices[i]-1];
      std::vector<typename Schema::IfcCartesianPoint> polygon;
      for (auto idx : face_indices)
      {
         auto& p = point_list[idx - 1];
         polygon.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize({ p[0],p[1],p[2] }));
      }
      auto polyloop = file.create<typename Schema::IfcPolyLoop>().initialize(polygon);
      auto face_bound = file.create<typename Schema::IfcFaceOuterBound>().initialize(polyloop, file.create<typename Schema::IfcBoolean>().initialize(true));
      std::vector<typename Schema::IfcFaceBound> face_bounds;
      face_bounds.push_back(face_bound);
      auto face = file.create<typename Schema::IfcFace>().initialize(face_bounds);
      faces.push_back(face);
   }
   auto shell = file.create<typename Schema::IfcClosedShell>().initialize(faces);
   auto faceted_brep = file.create<typename Schema::IfcFacetedBrep>().initialize(shell);

   std::vector<typename Schema::IfcRepresentationItem> representation_items;
   representation_items.push_back(faceted_brep);

   std::vector<typename Schema::IfcRepresentation> shape_representation_list;
   auto shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("Brep"), representation_items);
   shape_representation_list.push_back(shape_representation);
   StyleShapeRepresentation<Schema>(file, shape_representation, GetSurfaceStyle<Schema>(file, "Girder", SEGMENT_FILL_COLOR));
   auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);
   segment.setRepresentation(product_definition_shape);
}

template <typename Schema>
void CreatePrecastSegmentRepresentation(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CSegmentKey& segmentKey, typename Schema::IfcBeam segment, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   const CPrecastSegmentData* pSegment = pIBridgeDesc->GetPrecastSegmentData(segmentKey);
   pgsTypes::SegmentVariationType variationType = pSegment->GetVariationType();

   GET_IFACE2(pBroker, IBridge, pBridge);

   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   PoiList vPoi;
   pPoi->GetPointsOfInterest(segmentKey, POI_START_FACE | POI_END_FACE | POI_SECTCHANGE, &vPoi, POIFIND_OR);
   CHECK(2 <= vPoi.size());

   Float64 Ls = pBridge->GetSegmentLength(segmentKey);

   if (variationType == pgsTypes::svtParabolic)
   {
      // single parabola
      Float64 Lleft = pSegment->GetVariationLength(pgsTypes::sztLeftPrismatic);
      Float64 Lright = pSegment->GetVariationLength(pgsTypes::sztRightPrismatic);
      Float64 L = Ls - Lleft - Lright; // length of the non-prismatic portion of the segment
      IndexType nSections = 10; // break into nSections along the parabolic taper
      for (IndexType i = 0; i < nSections; i++)
      {
         Float64 X = Lleft + i * L / nSections;
         pgsPointOfInterest poi = pPoi->GetPointOfInterest(segmentKey, X);
         vPoi.push_back(poi);
      }
      pPoi->SortPoiList(&vPoi);
   }
   else if (variationType == pgsTypes::svtDoubleParabolic)
   {
      // double parabola
      IndexType nSections = 10; // break into nSections along the parabolic taper

      // left parabola
      Float64 Lleft = pSegment->GetVariationLength(pgsTypes::sztLeftPrismatic);
      Float64 Lt = pSegment->GetVariationLength(pgsTypes::sztLeftTapered);
      for (IndexType i = 0; i < nSections; i++)
      {
         Float64 X = Lleft + i * Lt / nSections;
         pgsPointOfInterest poi = pPoi->GetPointOfInterest(segmentKey, X);
         vPoi.push_back(poi);
      }

      // right parabola
      Float64 Lright = pSegment->GetVariationLength(pgsTypes::sztRightPrismatic);
      Float64 Lr = pSegment->GetVariationLength(pgsTypes::sztRightTapered);
      Lleft = Ls - Lright - Lr; // location of the left end of the right parabola
      for (IndexType i = 0; i < nSections; i++)
      {
         Float64 X = Lleft + i * Lr / nSections;
         pgsPointOfInterest poi = pPoi->GetPointOfInterest(segmentKey, X);
         vPoi.push_back(poi);
      }
      pPoi->SortPoiList(&vPoi);
   }



   CComPtr<IAngle> angle_start_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metStart, &angle_start_face);
   CComPtr<IAngle> angle_end_face;
   pBridge->GetSegmentAngle(segmentKey, pgsTypes::metEnd, &angle_end_face);

   Float64 start_face_angle, end_face_angle;
   angle_start_face->get_Value(&start_face_angle);
   angle_end_face->get_Value(&end_face_angle);

   // linear interpolation of skew angle along length of segment
   auto fn_cut_angle = [start_face_angle, end_face_angle, Ls](Float64 x)->Float64 {
      return std::lerp(start_face_angle, end_face_angle, x / Ls);
      };


   // create the solid model
   // build the girder model in a simple coordinate system, then use segment->setObjectPlacement(segment_placement) to position beam in space
   switch (options.beam_model)
   {
   case CIfcExportOptions::BeamModel::SectionedSolidHorizontal:
      GirderSegment_SectionedSolidHorizontal(file, pBroker, segmentKey, vPoi, fn_cut_angle, segment, options, pGeometricRepresentationSubContext);
      break;
   case CIfcExportOptions::BeamModel::PolygonalFaceSet:
      GirderSegment_PolygonalFaceSet(file, pBroker, segmentKey, vPoi, fn_cut_angle, segment, options, pGeometricRepresentationSubContext);
      break;
   case CIfcExportOptions::BeamModel::FacetedBrep:
      GirderSegment_FacetedBrep(file, pBroker, segmentKey, vPoi, fn_cut_angle, segment, options, pGeometricRepresentationSubContext);
      break;

   default:
      ASSERT(false);
   }



   // Place the segment in 3D space

   const pgsPointOfInterest& poiStart(vPoi.front());
   const pgsPointOfInterest& poiEnd(vPoi.back());

   CComPtr<IPoint2d> pntStart, pntEnd;
   pBridge->GetPoint(poiStart, pgsTypes::pcGlobal, &pntStart);
   pBridge->GetPoint(poiEnd, pgsTypes::pcGlobal, &pntEnd);

   GET_IFACE2(pBroker, IGirder, pGirder);

   Float64 sx, sy;
   pntStart->Location(&sx, &sy);
   Float64 sz = pGirder->GetTopGirderChordElevation(poiStart);

   Float64 ex, ey;
   pntEnd->Location(&ex, &ey);
   Float64 ez = pGirder->GetTopGirderChordElevation(poiEnd);

   WBFL::Geometry::Vector3d ref_direction(ex - sx, ey - sy, ez - sz); // along the length of the girder
   ref_direction.Normalize();
   WBFL::Geometry::Vector3d z(0, 0, 1); // true up direction
   WBFL::Geometry::Vector3d y = z.Cross(ref_direction); // cross product gives Y axis perpendicular to ref_direction and up
   WBFL::Geometry::Vector3d axis = ref_direction.Cross(y); // cross product gives Z axis of the girder
   
   
   typename Schema::IfcObjectPlacement segment_placement = {};
   if (options.model_elements == CIfcExportOptions::ModelElements::GirderOnly)
   {
      segment_placement = file.addLocalPlacement({});
   }
   else
   {
      if (options.beam_placement == CIfcExportOptions::BeamPlacement::Local)
      {
         segment_placement = file.addLocalPlacement({},
            sx, sy, sz,
            axis.X(), axis.Y(), axis.Z(),
            ref_direction.X(), ref_direction.Y(), ref_direction.Z());
      }
      else
      {
         auto directrix = GetAlignmentDirectrix(file, options);
         typename Schema::IfcCurve basis_curve = {};
         if (auto gc = directrix.template as<typename Schema::IfcGradientCurve>())
         {
            basis_curve = gc.BaseCurve();
         }
         else
         {
            basis_curve = directrix;
         }

         Float64 startStation, startElevation, startGrade;
         auto startPoint = GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

         Float64 station, offset;
         pBridge->GetStationAndOffset(poiStart, &station, &offset);
         // per PGSuper, positive offset is to the right, per IFC, positive value is to the left.... use -offset
         auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(station - startStation), -offset, sz, std::nullopt, basis_curve);
         auto a2pl = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde,
            file.create<typename Schema::IfcDirection>().initialize({ axis.X(), axis.Y(), axis.Z() }),
            file.create<typename Schema::IfcDirection>().initialize({ ref_direction.X(),ref_direction.Y(),ref_direction.Z() })
         );

         auto fallback_placement = file.addPlacement3d(sx, sy, sz,
            axis.X(), axis.Y(), axis.Z(),
            ref_direction.X(), ref_direction.Y(), ref_direction.Z());

         segment_placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, a2pl, fallback_placement);
      }
   }

   segment.setObjectPlacement(segment_placement);
}

template <typename Schema>
void CreatePrecastSegmentMaterials(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CSegmentKey& segmentKey, typename Schema::IfcBeam segment)
{
   USES_CONVERSION;
   GET_IFACE2(pBroker, IMaterials, pMaterials);

   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   PoiList vPoi;
   pPoi->GetPointsOfInterest(segmentKey, POI_RELEASED_SEGMENT | POI_5L, &vPoi);
   CHECK(vPoi.size() == 1);
   const pgsPointOfInterest& poiMS = vPoi.front();

   Float64 fc = pMaterials->GetSegmentFc28(segmentKey);
   Float64 max_agg_size = pMaterials->GetSegmentMaxAggrSize(segmentKey);

   ExportContext context{ pBroker, &options };
   context.segment = segmentKey;
   auto material = GetConcreteMaterial<Schema>(file, pBroker, options, fc, max_agg_size, ElementKind::Girder, context);

   // need a list of entities that are associated with this material
   // right now we are creating a unique material for each segment but we still need the list
   std::vector<typename Schema::IfcDefinitionSelect> segments;
   segments.push_back(segment);

   // associate the material with the segment (ie segments collection)
   auto rel_associates_materials = file.create<typename Schema::IfcRelAssociatesMaterial>().initialize(ifcopenshell::global_id(), {}, std::string("Associates_Concrete_to_Precast_Segment"), std::nullopt, segments, material);
}

template <typename Schema>
void CreatePrecastSegmentStrandRepresentation(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CSegmentKey& segmentKey, typename Schema::IfcBeam beam, RebarRelationshipBatch<Schema>& rebar_batch)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   PoiList vPoi;
   pPoi->GetPointsOfInterest(segmentKey, POI_START_FACE | POI_END_FACE | POI_SECTCHANGE, &vPoi, POIFIND_OR);
   CHECK(2 <= vPoi.size());

   const pgsPointOfInterest& poiStart(vPoi.front());
   const pgsPointOfInterest& poiEnd(vPoi.back());

   CreateStrands<Schema>(file, pBroker, options, poiStart, poiEnd, beam, rebar_batch);
}

template <typename Schema>
void CreateLongitudinalRebarRepresentation(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CSegmentKey& segmentKey, typename Schema::IfcBeam beam,typename Schema::IfcElementAssembly rebar_assembly, RebarRelationshipBatch<Schema>& rebar_batch)
{
   if (!options.include_rebar)
      return;

   USES_CONVERSION;

   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   PoiList vPoi;
   pPoi->GetPointsOfInterest(segmentKey, POI_START_FACE | POI_END_FACE | POI_SECTCHANGE, &vPoi, POIFIND_OR);
   CHECK(2 <= vPoi.size());

   const pgsPointOfInterest& poiStart(vPoi.front());
   const pgsPointOfInterest& poiEnd(vPoi.back());


   GET_IFACE2(pBroker, IMaterials, pMaterials);
   WBFL::Materials::Rebar::Type rebar_type;
   WBFL::Materials::Rebar::Grade rebar_grade;
   pMaterials->GetSegmentLongitudinalRebarMaterial(segmentKey, &rebar_type, &rebar_grade);
   const auto* pRebar = WBFL::LRFD::RebarPool::GetInstance()->FindRebar(rebar_type, rebar_grade, WBFL::Materials::Rebar::Size::bs3);
   auto rebar_material = GetRebarMaterial(file, pBroker, options, pRebar);
   
   CreateLongitudinalRebars<Schema>(file, pBroker, options, poiStart, poiEnd, rebar_material, rebar_assembly, rebar_batch);
}


template <typename Schema>
void CreateStirrupRepresentation(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CSegmentKey& segmentKey, typename Schema::IfcBeam beam, typename Schema::IfcElementAssembly rebar_assembly, RebarRelationshipBatch<Schema>& rebar_batch)
{
   if (!options.include_rebar)
      return;

   USES_CONVERSION;

   // For now, we only do stirrups for WF-Beams (that's because stirrups are dummy rebars)
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   const CBridgeDescription2* pBridgeDesc = pIBridgeDesc->GetBridgeDescription();
   const CGirderGroupData* pGroup = pBridgeDesc->GetGirderGroup(segmentKey.groupIndex);
   const GirderLibraryEntry* pGdrEntry = pGroup->GetGirderLibraryEntry(segmentKey.girderIndex);
   auto beam_factory = pGdrEntry->GetBeamFactory();
   if (!::IsEqualGUID(beam_factory->GetFamilyCLSID(), CLSID_WFBeamFamily))
      return;


   GET_IFACE2(pBroker, IMaterials, pMaterials);
   WBFL::Materials::Rebar::Type rebar_type;
   WBFL::Materials::Rebar::Grade rebar_grade;
   pMaterials->GetSegmentLongitudinalRebarMaterial(segmentKey, &rebar_type, &rebar_grade);
   const auto* pRebar = WBFL::LRFD::RebarPool::GetInstance()->FindRebar(rebar_type, rebar_grade, WBFL::Materials::Rebar::Size::bs3);
   auto rebar_material = GetRebarMaterial(file, pBroker, options, pRebar);

   CreateStirrups<Schema>(file, pBroker, options, segmentKey, rebar_material, rebar_assembly, rebar_batch);
}


template <typename Schema>
void CreatePrecastSegmentReinforcing(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const std::string& name, const CSegmentKey& segmentKey, typename Schema::IfcBeam beam, RebarRelationshipBatch<Schema>& rebar_batch)
{
   auto rebar_assembly = file.create<typename Schema::IfcElementAssembly>().initialize(
      ifcopenshell::global_id(),
      {}, // OwnerHistory
      std::string("Rebar - ") + name, // Name
      std::nullopt, // Description
      std::nullopt, // ObjectType
      file.addLocalPlacement(beam.ObjectPlacement()), // ObjectPlacement, place rebar assembly relative to the beam
      {}, // Representation
      std::nullopt, // Tag
      Schema::IfcAssemblyPlaceEnum::IfcAssemblyPlace_FACTORY, // AssemblyPlace
      Schema::IfcElementAssemblyTypeEnum::IfcElementAssemblyType_REINFORCEMENT_UNIT // PredefinedType
   );

   // aggregate the rebar assembly with its beam
   file.addRelatedObject<typename Schema::IfcRelAggregates>(beam, rebar_assembly);

   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::ReinforcementCage, rebar_assembly, options);
      WritePropertySets<Schema>(file, ElementKind::ReinforcementCage, rebar_assembly, ExportContext{ pBroker, &options });
   }

   CreateLongitudinalRebarRepresentation<Schema>(file, pBroker, options, segmentKey, beam, rebar_assembly, rebar_batch);
   CreateStirrupRepresentation<Schema>(file, pBroker, options, segmentKey, beam, rebar_assembly, rebar_batch);
}

template <typename Schema>
void CreateClosureJointRepresentation(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CClosureKey& closureKey, typename Schema::IfcBeam closureJoint, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IIntervals, pIntervals);
   IntervalIndexType intervalIdx = pIntervals->GetCompositeClosureJointInterval(closureKey);

   CSegmentKey prevSegmentKey(closureKey);
   CSegmentKey nextSegmentKey(closureKey.groupIndex, closureKey.girderIndex, closureKey.segmentIndex + 1);

   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   PoiList vPrevSegmentPoi;
   pPoi->GetPointsOfInterest(prevSegmentKey, POI_END_FACE, &vPrevSegmentPoi);
   CHECK(vPrevSegmentPoi.size() == 1);

   PoiList vNextSegmentPoi;
   pPoi->GetPointsOfInterest(nextSegmentKey, POI_START_FACE, &vNextSegmentPoi);
   CHECK(vNextSegmentPoi.size() == 1);

   const pgsPointOfInterest& poiStart(vPrevSegmentPoi.front());
   const pgsPointOfInterest& poiEnd(vNextSegmentPoi.front());

   GET_IFACE2(pBroker, IBridge, pBridge);
   CComPtr<IPoint2d> pntStart, pntEnd;
   pBridge->GetPoint(poiStart, pgsTypes::pcGlobal, &pntStart);
   pBridge->GetPoint(poiEnd, pgsTypes::pcGlobal, &pntEnd);

   GET_IFACE2(pBroker, IGirder, pGirder);
   Float64 sx, sy;
   pntStart->Location(&sx, &sy);
   Float64 sz = pGirder->GetTopGirderChordElevation(poiStart);


   Float64 ex, ey;
   pntEnd->Location(&ex, &ey);
   Float64 ez = pGirder->GetTopGirderChordElevation(poiEnd);

   Float64 Lc = pBridge->GetClosureJointLength(closureKey); // this is a plan length distance, we need the length along the grade
   Float64 slope = (ez - sz) / Lc;

   GET_IFACE2(pBroker, IShapes, pShapes);
   std::vector<typename Schema::IfcCartesianPoint> girder_line_points;
   girder_line_points.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<double>{0, 0, 0}));
   girder_line_points.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<double>{Lc, 0, 0}));
   auto girder_line = file.create<typename Schema::IfcPolyline>().initialize(girder_line_points);


   std::vector<typename Schema::IfcProfileDef> cross_sections;
   cross_sections.push_back(CreateSectionProfile<Schema>(file, pShapes, poiStart, intervalIdx, options));
   cross_sections.push_back(CreateSectionProfile<Schema>(file, pShapes, poiEnd, intervalIdx, options));

   std::vector<typename Schema::IfcRepresentationItem> representation_items;

   std::string representation_type;
   std::vector<typename Schema::IfcAxis2PlacementLinear> cross_section_positions;
   auto pde_start = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(0.0), std::nullopt, std::nullopt, std::nullopt, girder_line);
   auto pde_end = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(Lc), std::nullopt, std::nullopt, std::nullopt, girder_line);
   auto start_section = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde_start, {}, {});
   auto end_section = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde_end, {}, {});
   cross_section_positions.push_back(start_section);
   cross_section_positions.push_back(end_section);

   auto sectioned_solid = file.create<typename Schema::IfcSectionedSolidHorizontal>().initialize(girder_line, cross_sections, cross_section_positions);

   representation_items.push_back(sectioned_solid);

   std::vector<typename Schema::IfcRepresentation> shape_representation_list;
   auto shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("AdvancedSweptSolid"), representation_items);
   shape_representation_list.push_back(shape_representation);
   StyleShapeRepresentation<Schema>(file, shape_representation, GetSurfaceStyle<Schema>(file, "Closure Joint", CLOSURE_FILL_COLOR));
   auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);

   // Place the segment in 3D space
   WBFL::Geometry::Vector3d ref_direction(ex - sx, ey - sy, ez - sz); // along the length of the girder
   ref_direction.Normalize();
   WBFL::Geometry::Vector3d z(0, 0, 1); // true up direction
   WBFL::Geometry::Vector3d y = z.Cross(ref_direction); // cross product gives Y axis perpendicular to ref_direction and up
   WBFL::Geometry::Vector3d axis = ref_direction.Cross(y); // cross product gives Z axis of the girder

   typename Schema::IfcObjectPlacement closure_placement;
   if (options.beam_placement == CIfcExportOptions::BeamPlacement::Local)
   {
      closure_placement = file.addLocalPlacement({},
         sx, sy, sz,
         axis.X(), axis.Y(), axis.Z(),
         ref_direction.X(), ref_direction.Y(), ref_direction.Z());
   }
   else
   {
      auto directrix = GetAlignmentDirectrix(file, options);
      typename Schema::IfcCurve basis_curve;
      if (auto gc = directrix.template as<typename Schema::IfcGradientCurve>())
      {
         basis_curve = gc.BaseCurve();
      }
      else
      {
         basis_curve = directrix;
      }

      Float64 startStation, startElevation, startGrade;
      auto startPoint = GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

      Float64 station, offset;
      pBridge->GetStationAndOffset(poiStart, &station, &offset);
      auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(station - startStation), offset, sz, std::nullopt, basis_curve);
      auto a2pl = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde,
         file.create<typename Schema::IfcDirection>().initialize({ axis.X(), axis.Y(), axis.Z() }),
         file.create<typename Schema::IfcDirection>().initialize({ ref_direction.X(),ref_direction.Y(),ref_direction.Z() })
      );

      auto fallback_placement = file.addPlacement3d(sx, sy, sz,
         axis.X(), axis.Y(), axis.Z(),
         ref_direction.X(), ref_direction.Y(), ref_direction.Z());

      closure_placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, a2pl, fallback_placement);
   }
   closureJoint.setObjectPlacement(closure_placement);
   closureJoint.setRepresentation(product_definition_shape);
}

// true if two points of a section are within 0.001 m of each other
bool HasCoincidentPoints(IPoint2dCollection* polyPoints)
{
   IndexType nPoints;
   polyPoints->get_Count(&nPoints);
   std::vector<std::pair<Float64, Float64>> points;
   for (IndexType idx = 0; idx < nPoints; idx++)
   {
      CComPtr<IPoint2d> point;
      polyPoints->get_Item(idx, &point);
      Float64 x, y;
      point->Location(&x, &y);
      points.emplace_back(x, y);
   }
   if (1 < points.size() && IsEqual(points.front().first, points.back().first, 0.001) && IsEqual(points.front().second, points.back().second, 0.001))
      points.pop_back(); // a closed polygon, closed by repeating the first point
   for (size_t i = 0; i < points.size(); i++)
   {
      for (size_t j = i + 1; j < points.size(); j++)
      {
         if (IsZero(sqrt(pow(points[j].first - points[i].first, 2) + pow(points[j].second - points[i].second, 2)), 0.001))
            return true;
      }
   }
   return false;
}

// The cut line of a deck or barrier section, to the left, at cut_angle from the alignment's normal to the right
// (normal_angle); cut_angle is PI_OVER_2 for a cut normal to the alignment
CComPtr<IDirection> GetCutDirection(Float64 normal_angle, Float64 cut_angle)
{
   CComPtr<IDirection> objCutDirection;
   objCutDirection.CoCreateInstance(CLSID_Direction);
   objCutDirection->put_Value(normal_angle + cut_angle + PI_OVER_2);
   return objCutDirection;
}

template <typename Schema>
void CreateSlab(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, typename Schema::IfcBridgePart deck, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   // The deck and its haunches are one element (they are cast together) with several representation items: the slab without
   // the haunches, swept along the alignment, and a haunch over each mating surface of each segment, swept along the segment.
   // The slab shape without haunches has the same points at every station, including skewed ends where a cut misses girders,
   // which a single slab solid with haunches can't have.
   GET_IFACE2(pBroker, IBridge, pBridge);
   USES_CONVERSION;

   if (pBridge->GetDeckType() == pgsTypes::sdtNone)
      return;

   GET_IFACE2(pBroker, IEAFDisplayUnits, pDisplayUnits);
   auto station_format = pDisplayUnits->GetStationFormat();

   Float64 startBrgStation = pBridge->GetBearingStation(0, pgsTypes::Ahead);
   Float64 endBrgStation = pBridge->GetBearingStation(pBridge->GetPierCount() - 1, pgsTypes::Back);

   CComPtr<IAngle> objAngle;
   pBridge->GetPierSkew(0, &objAngle);
   Float64 start_skew;
   objAngle->get_Value(&start_skew);
   objAngle.Release();
   pBridge->GetPierSkew(pBridge->GetPierCount() - 1, &objAngle);
   Float64 end_skew;
   objAngle->get_Value(&end_skew);

   auto fn_cut_angle = [start_skew, end_skew, startBrgStation, L = endBrgStation - startBrgStation](Float64 station)->Float64 { return PI_OVER_2 + std::lerp(start_skew, end_skew, (station - startBrgStation) / L); };

   // get the directrix line of the alignment
   auto directrix = GetAlignmentDirectrix(file,options);

   Float64 startStation, startElevation, startGrade;
   auto startPoint = GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   IndexType nDeckSections = NUM_DECK_SECTIONS;

   IndexType point_count = INVALID_INDEX; // the number of points of the deck sections, set by the first one

   GET_IFACE2(pBroker, IShapes, pShapes);
   GET_IFACE2(pBroker, IRoadway, pAlignment);
   std::vector<typename Schema::IfcProfileDef> cross_sections;
   std::vector<typename Schema::IfcAxis2PlacementLinear> cross_section_positions;
   for (IndexType i = 0; i <= nDeckSections; i++)
   {
      auto station = i * (endBrgStation - startBrgStation) / nDeckSections + startBrgStation;

      // The deck is cut along a line whose skew goes from the start pier's to the end pier's, so the sections at the ends
      // are along the CL bearings and each section has the deck's elevations along its own cut line
      CComPtr<IDirection> objNormal;
      pAlignment->GetBearingNormal(station, &objNormal); // normal to the right
      Float64 normal_angle;
      objNormal->get_Value(&normal_angle);
      auto cut_angle = fn_cut_angle(station);

      CComPtr<IShape> slab_shape;
      pShapes->GetSlabShapeWithoutHaunches(station, GetCutDirection(normal_angle, cut_angle), &slab_shape);

      // All of the deck cross sections must have exactly the same number of points, and no two points of a section may be
      // at the same place, or it is an invalid IFC representation. The slab shape without haunches has the same points at
      // every station; a section that doesn't, or that has coincident points, is left out (a safeguard)
      CComPtr<IPoint2dCollection> polyPoints;
      slab_shape->get_PolyPoints(&polyPoints);
      IndexType nPoints;
      polyPoints->get_Count(&nPoints);
      std::string problem;
      if (point_count != INVALID_INDEX && point_count != nPoints)
         problem = "it has " + std::to_string(nPoints) + " points instead of " + std::to_string(point_count);
      if (problem.empty() && HasCoincidentPoints(polyPoints))
         problem = "two of its points are at the same place";
      if (!problem.empty())
      {
         std::ostringstream os;
         os << "The deck section at station " << T2A(WBFL::COGO::Station(station).AsString(station_format).c_str()) << " is left out of the deck solid: " << problem << ".";
         WBFL::System::Logger::Warning(os.str());
         continue;
      }
      point_count = nPoints;

      double elev = pAlignment->GetElevation(station, 0.0);
      CComQIPtr<IXYPosition> pos(slab_shape);
      pos->Offset(0.0, -elev);

      auto polyline = CreatePolyline<Schema>(file, slab_shape, options); // the offsets are along the cut line

      std::ostringstream os;
      os << "Deck Section at Station " << T2A(WBFL::COGO::Station(station).AsString(station_format).c_str());
      auto deck_perimeter = file.create<typename Schema::IfcArbitraryClosedProfileDef>().initialize(Schema::IfcProfileTypeEnum::IfcProfileType_AREA, os.str(), polyline);
      cross_sections.push_back(deck_perimeter);


      auto distance_along = station - startStation;
      auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(distance_along), std::nullopt, std::nullopt, std::nullopt, directrix);
      auto rd = file.create<typename Schema::IfcDirection>().initialize({ cos(normal_angle + cut_angle),sin(normal_angle + cut_angle),0.0 }); // normal to the plane of the cross section
      auto axis = file.create<typename Schema::IfcDirection>().initialize({ 0,0,1 }); // up
      auto deck_section_placement = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde, axis, rd);
      cross_section_positions.push_back(deck_section_placement);

   }

   std::vector<typename Schema::IfcRepresentationItem> representation_items;
   auto sectioned_solid = file.create<typename Schema::IfcSectionedSolidHorizontal>().initialize(directrix, cross_sections, cross_section_positions);
   representation_items.push_back(sectioned_solid);

   // Haunches, one solid over each mating surface of each segment, swept along the CL of the segment.
   // The directrix is the CL segment at elevation 0 so the haunch profiles are at their elevations.
   {
      GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
      GET_IFACE2(pBroker, IGirder, pGirder);

      // true if the points of a haunch shape make a valid profile: at least 3 points and no zero length edges
      auto is_valid_profile = [](IShape* shape, IndexType* pnPoints)
         {
            CComPtr<IPoint2dCollection> points;
            shape->get_PolyPoints(&points);
            points->get_Count(pnPoints);
            if (*pnPoints < 3)
               return false;
            for (IndexType i = 0; i < *pnPoints; i++)
            {
               CComPtr<IPoint2d> a, b;
               points->get_Item(i, &a);
               points->get_Item((i + 1) % *pnPoints, &b);
               Float64 d;
               a->DistanceEx(b, &d);
               if (d < 1.0e-6)
                  return false;
            }
            return true;
         };

      // The deck's ends: the planes of its first and last sections, through the alignment at the CL bearing stations along
      // the skewed cut lines. A haunch ends where its segment crosses them, with its end section in that plane, so the haunches
      // end on the deck's skewed ends
      struct DeckEnd { WBFL::Geometry::Vector3d point; WBFL::Geometry::Vector3d normal; };
      auto deck_end = [&](Float64 station)
         {
            CComPtr<IPoint2d> pnt;
            pAlignment->GetPoint(station, 0.0, nullptr, pgsTypes::pcGlobal, &pnt);
            Float64 x, y;
            pnt->Location(&x, &y);
            CComPtr<IDirection> objNormal;
            pAlignment->GetBearingNormal(station, &objNormal);
            Float64 normal_angle;
            objNormal->get_Value(&normal_angle);
            Float64 angle = normal_angle + fn_cut_angle(station);
            return DeckEnd{ WBFL::Geometry::Vector3d(x, y, 0.0), WBFL::Geometry::Vector3d(cos(angle), sin(angle), 0.0) }; // the normal points ahead
         };
      const DeckEnd deck_start = deck_end(startBrgStation);
      const DeckEnd deck_finish = deck_end(endBrgStation);

      GroupIndexType nGroups = pIBridgeDesc->GetGirderGroupCount();
      for (GroupIndexType grpIdx = 0; grpIdx < nGroups; grpIdx++)
      {
         GirderIndexType nGirders = pIBridgeDesc->GetGirderGroup(grpIdx)->GetGirderCount();
         for (GirderIndexType gdrIdx = 0; gdrIdx < nGirders; gdrIdx++)
         {
            CGirderKey girderKey(grpIdx, gdrIdx);
            MatingSurfaceIndexType nMatingSurfaces = pGirder->GetMatingSurfaceCount(girderKey);
            SegmentIndexType nSegments = pIBridgeDesc->GetGirder(girderKey)->GetSegmentCount();
            for (SegmentIndexType segIdx = 0; segIdx < nSegments; segIdx++)
            {
               CSegmentKey segmentKey(grpIdx, gdrIdx, segIdx);
               Float64 Ls = pBridge->GetSegmentLength(segmentKey);

               CComPtr<IPoint2d> pntPier1, pntEnd1, pntBrg1, pntBrg2, pntEnd2, pntPier2;
               pGirder->GetSegmentEndPoints(segmentKey, pgsTypes::pcGlobal, &pntPier1, &pntEnd1, &pntBrg1, &pntBrg2, &pntEnd2, &pntPier2);
               Float64 x1, y1, x2, y2;
               pntEnd1->Location(&x1, &y1);
               pntEnd2->Location(&x2, &y2);
               WBFL::Geometry::Vector3d segment_direction(x2 - x1, y2 - y1, 0.0);
               segment_direction.Normalize();

               // the haunch is only where the slab is, between the deck's ends. Xs where the segment crosses a deck end
               WBFL::Geometry::Vector3d segment_start(x1, y1, 0.0);
               auto crossing = [&](const DeckEnd& end) { return (end.point - segment_start).Dot(end.normal) / segment_direction.Dot(end.normal); };
               Float64 Xs_deck_start = crossing(deck_start);
               Float64 Xs_deck_end = crossing(deck_finish);
               bool bCutAtStart = (0.0 < Xs_deck_start);
               bool bCutAtEnd = (Xs_deck_end < Ls);
               Float64 Xs_start = (bCutAtStart ? Xs_deck_start : 0.0);
               Float64 Xs_end = (bCutAtEnd ? Xs_deck_end : Ls);
               if (Xs_end <= Xs_start)
                  continue; // the segment is beyond the slab

               // the cut angle of a section in a deck end's plane (CreatePolyline's: PI_OVER_2 for a section normal to the segment)
               auto end_cut_angle = [&](const DeckEnd& end) { return PI_OVER_2 - acos(std::clamp(segment_direction.Dot(end.normal), -1.0, 1.0)); };

               for (MatingSurfaceIndexType msIdx = 0; msIdx < nMatingSurfaces; msIdx++)
               {
                  // the haunch shapes along the segment. All of the profiles must have the same number of points
                  std::vector<std::pair<Float64, CComPtr<IShape>>> shapes;
                  IndexType point_count = INVALID_INDEX;
                  bool bValid = true;
                  for (IndexType i = 0; i <= NUM_HAUNCH_SECTIONS; i++)
                  {
                     Float64 Xs = Xs_start + i * (Xs_end - Xs_start) / NUM_HAUNCH_SECTIONS;
                     CComPtr<IShape> haunch_shape;
                     pShapes->GetHaunchShape(segmentKey, Xs, msIdx, &haunch_shape);
                     IndexType nPoints;
                     if (haunch_shape == nullptr || !is_valid_profile(haunch_shape, &nPoints) || (point_count != INVALID_INDEX && nPoints != point_count))
                     {
                        bValid = false;
                        break;
                     }
                     point_count = nPoints;
                     shapes.emplace_back(Xs, haunch_shape);
                  }

                  std::_tostringstream os_name;
                  os_name << _T("Haunch, ") << SEGMENT_LABEL(segmentKey);
                  if (1 < nMatingSurfaces) os_name << _T(", Mating Surface ") << (msIdx + 1);
                  std::string haunch_name(T2A(os_name.str().c_str()));

                  if (!bValid)
                  {
                     std::ostringstream os;
                     os << haunch_name << " was not modeled. The haunch depth is too small for a valid cross section.";
                     WBFL::System::Logger::Info(os.str().c_str());
                     continue;
                  }

                  std::vector<typename Schema::IfcCartesianPoint> segment_line_points;
                  segment_line_points.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<double>{x1, y1, 0.0}));
                  segment_line_points.push_back(file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<double>{x2, y2, 0.0}));
                  auto segment_line = file.create<typename Schema::IfcPolyline>().initialize(segment_line_points);

                  std::vector<typename Schema::IfcProfileDef> haunch_sections;
                  std::vector<typename Schema::IfcAxis2PlacementLinear> haunch_section_positions;
                  for (IndexType i = 0; i < shapes.size(); i++)
                  {
                     auto& [Xs, haunch_shape] = shapes[i];
                     const DeckEnd* end = (i == 0 && bCutAtStart ? &deck_start : (i == shapes.size() - 1 && bCutAtEnd ? &deck_finish : nullptr));
                     auto polyline = CreatePolyline<Schema>(file, haunch_shape, options, end ? end_cut_angle(*end) : PI_OVER_2);
                     haunch_sections.push_back(file.create<typename Schema::IfcArbitraryClosedProfileDef>().initialize(Schema::IfcProfileTypeEnum::IfcProfileType_AREA, haunch_name, polyline));

                     auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(Xs), std::nullopt, std::nullopt, std::nullopt, segment_line);
                     const auto& normal = (end ? end->normal : segment_direction);
                     auto rd = file.create<typename Schema::IfcDirection>().initialize({ normal.X(), normal.Y(), 0.0 }); // normal to the plane of the cross section
                     auto axis = file.create<typename Schema::IfcDirection>().initialize({ 0,0,1 }); // up
                     haunch_section_positions.push_back(file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde, axis, rd));
                  }

                  representation_items.push_back(file.create<typename Schema::IfcSectionedSolidHorizontal>().initialize(segment_line, haunch_sections, haunch_section_positions));
               }
            }
         }
      }
   }


   auto alignment = file.getSingle<typename Schema::IfcAlignment>();
   auto deck_placement = alignment.ObjectPlacement();

   std::vector<typename Schema::IfcRepresentation> shape_representation_list;
   auto shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("AdvancedSweptSolid"), representation_items);
   shape_representation_list.push_back(shape_representation);
   StyleShapeRepresentation<Schema>(file, shape_representation, GetSurfaceStyle<Schema>(file, "Deck", DECK_FILL_COLOR));
   auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);


   auto slab = file.create<typename Schema::IfcSlab>().initialize(ifcopenshell::global_id(), {}, std::string("Deck Slab"), std::nullopt, std::nullopt, deck_placement, product_definition_shape, std::nullopt,
      Schema::IfcSlabTypeEnum::IfcSlabType_FLOOR); // see Ifc 4x3 6.1.2.19.2 (FLOOR represents a bridge deck), name is option but AASHTO IDS requires it
   Identify(options, roundtrip_key::Deck(), slab);



   GET_IFACE2(pBroker, IMaterials, pMaterials);
   auto fc = pMaterials->GetDeckFc28();
   auto max_agg_size = pMaterials->GetDeckMaxAggrSize();
   ExportContext context{ pBroker, &options };
   auto material = GetConcreteMaterial<Schema>(file, pBroker, options, fc, max_agg_size, ElementKind::Deck, context);

   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::Deck, slab, options);

      WritePropertySets<Schema>(file, ElementKind::Deck, slab, context);
   }

   RecordExportedElement<Schema>([&](auto& elements) { elements.slab = slab; });
   CallExportHook<Schema>("OnDeck", &IfcExport::IHooks::OnDeck, slab);

   // need a list of entities that are associated with this material
   // right now we are creating a unique material for the deck slab
   std::vector<typename Schema::IfcDefinitionSelect> slabs;
   slabs.push_back(slab);

   // associate the material with the slab
   auto rel_associates_materials = file.create<typename Schema::IfcRelAssociatesMaterial>().initialize(ifcopenshell::global_id(), {}, std::nullopt, std::nullopt, slabs, material);


   // these are PGSuper specific properties.
   //GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   //const auto* deck_desc = pIBridgeDesc->GetDeckDescription();

   //std::vector<typename Schema::IfcProperty> deck_properties;
   //deck_properties.push_back(file.create<typename Schema::IfcPropertySingleValue>().initialize(std::string("GrossDepth"), std::nullopt, file.create<typename Schema::IfcLengthMeasure>().initialize(deck_desc->GrossDepth), {}));
   //deck_properties.push_back(file.create<typename Schema::IfcPropertySingleValue>().initialize(std::string("LeftEdgeDepth"), std::nullopt, file.create<typename Schema::IfcLengthMeasure>().initialize(deck_desc->OverhangEdgeDepth[pgsTypes::stLeft]), {}));
   //deck_properties.push_back(file.create<typename Schema::IfcPropertySingleValue>().initialize(std::string("RightEdgeDepth"), std::nullopt, file.create<typename Schema::IfcLengthMeasure>().initialize(deck_desc->OverhangEdgeDepth[pgsTypes::stRight]), {}));

   //std::vector<typename Schema::IfcValue> station_list;
   //std::vector<typename Schema::IfcValue> left_list;
   //std::vector<typename Schema::IfcValue> right_list;
   //for (const auto& deck_point : deck_desc->DeckEdgePoints)
   //{
   //   station_list.push_back(file.create<typename Schema::IfcLengthMeasure>().initialize(deck_point.Station));
   //   left_list.push_back(file.create<typename Schema::IfcLengthMeasure>().initialize(deck_point.LeftEdge));   
   //   right_list.push_back(file.create<typename Schema::IfcLengthMeasure>().initialize(deck_point.RightEdge));
   //}
   //deck_properties.push_back(file.create<typename Schema::IfcPropertyListValue>().initialize(std::string("Stations"), std::nullopt, station_list, {}));
   //deck_properties.push_back(file.create<typename Schema::IfcPropertyListValue>().initialize(std::string("LeftEdges"), std::nullopt, left_list, {}));
   //deck_properties.push_back(file.create<typename Schema::IfcPropertyListValue>().initialize(std::string("RightEdges"), std::nullopt, right_list, {}));

   //auto pset_deck = file.create<typename Schema::IfcPropertySet>().initialize(ifcopenshell::global_id(), {}, std::string("pgsDeck"), std::nullopt, deck_properties);
   //
   //std::vector<typename Schema::IfcObjectDefinition> decks;
   //decks.push_back(slab);
   //auto rel_defines_by_properties = file.create<typename Schema::IfcRelDefinesByProperties>().initialize(ifcopenshell::global_id(), {}, std::string("Defines slab edge offset geometry"), std::nullopt, decks, pset_deck);
   //

   file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(deck, slab);
}


template <typename Schema>
void CreateBarrierSystemRepresentation(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, pgsTypes::TrafficBarrierOrientation tbOrientation, typename Schema::IfcProduct barrier, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   GET_IFACE2(pBroker, IBarriers, pBarriers);

   bool bHasSidewalk = pBarriers->HasSidewalk(tbOrientation);
   bool bHasInteriorBarrier = pBarriers->HasInteriorBarrier(tbOrientation);

   IndexType nShapesPerBarrier = 1 + (bHasSidewalk ? 1 : 0) + (bHasInteriorBarrier ? 1 : 0);

   GET_IFACE2(pBroker, IBridge, pBridge);
   Float64 startBrgStation = pBridge->GetBearingStation(0, pgsTypes::Ahead);
   Float64 endBrgStation = pBridge->GetBearingStation(pBridge->GetPierCount() - 1, pgsTypes::Back);


   CComPtr<IAngle> objAngle;
   pBridge->GetPierSkew(0, &objAngle);
   Float64 start_skew;
   objAngle->get_Value(&start_skew);
   objAngle.Release();
   pBridge->GetPierSkew(pBridge->GetPierCount() - 1, &objAngle);
   Float64 end_skew;
   objAngle->get_Value(&end_skew);

   auto fn_cut_angle = [start_skew, end_skew, startBrgStation, L = endBrgStation - startBrgStation](Float64 station)->Float64 { return PI_OVER_2 + std::lerp(start_skew, end_skew, (station - startBrgStation) / L); };

   IndexType nSections = NUM_DECK_SECTIONS;
   std::vector<std::pair<Float64,CComPtr<IShape>>> barrier_shapes;

   GET_IFACE2(pBroker, IShapes, pShapes);
   GET_IFACE2(pBroker, IRoadway, pAlignment);

   // the barriers are cut along the deck's cut lines (see CreateSlab), so each section has the deck edge's elevation
   auto barrier_cut_direction = [&](Float64 station)
      {
         CComPtr<IDirection> objNormal;
         pAlignment->GetBearingNormal(station, &objNormal); // normal to the right
         Float64 normal_angle;
         objNormal->get_Value(&normal_angle);
         return GetCutDirection(normal_angle, fn_cut_angle(station));
      };
   if (tbOrientation == pgsTypes::tboLeft)
   {
      for (IndexType i = 0; i <= nSections; i++)
      {
         auto station = i * (endBrgStation - startBrgStation) / nSections + startBrgStation;
         CComPtr<IShape> shape;
         pShapes->GetLeftTrafficBarrierShape(station, barrier_cut_direction(station), &shape);

         double elev = pAlignment->GetElevation(station, 0.0);
         CComQIPtr<IXYPosition> pos(shape);
         pos->Offset(0.0, -elev);

         barrier_shapes.emplace_back(station,shape);
      }
   }
   else
   {
      for (IndexType i = 0; i <= nSections; i++)
      {
         auto station = i * (endBrgStation - startBrgStation) / nSections + startBrgStation;
         CComPtr<IShape> shape;
         pShapes->GetRightTrafficBarrierShape(station, barrier_cut_direction(station), &shape);

         double elev = pAlignment->GetElevation(station, 0.0);
         CComQIPtr<IXYPosition> pos(shape);
         pos->Offset(0.0, -elev);

         barrier_shapes.emplace_back(station, shape);
      }
   }

   // get the directrix line of the alignment
   auto directrix = GetAlignmentDirectrix(file, options);

   Float64 startStation, startElevation, startGrade;
   auto startPoint = GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   std::vector<typename Schema::IfcAxis2PlacementLinear> cross_section_positions;
   std::vector<std::vector<typename Schema::IfcProfileDef>> cross_sections;
   for (int i = 0; i < nShapesPerBarrier; i++)
   {
      std::vector<typename Schema::IfcProfileDef> ptr;
      cross_sections.push_back(ptr);
   }

   for(auto [station,barrier_shape] : barrier_shapes)
   {
      CComQIPtr<ICompositeShape> composite(barrier_shape);
      if (!composite)
      {
         CComPtr<ICompositeShape> compShape;
         compShape.CoCreateInstance(CLSID_CompositeShape);
         compShape->AddShape(barrier_shape, VARIANT_FALSE);
         composite = compShape;
      }

#if defined _DEBUG
      IndexType _nShapes;
      composite->get_Count(&_nShapes);
      CHECK(nShapesPerBarrier == _nShapes); // if this fires the actual number of shapes is not the same as the expected number of shapes
#endif

      auto cut_angle = fn_cut_angle(station);


      CComPtr<IDirection> objDir;
      pAlignment->GetBearingNormal(station, &objDir);
      Float64 normal_angle;
      objDir->get_Value(&normal_angle);

      auto distance_along = station - startStation;
      auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(distance_along), std::nullopt, std::nullopt, std::nullopt, directrix);
      auto rd = file.create<typename Schema::IfcDirection>().initialize({ cos(normal_angle + cut_angle),sin(normal_angle + cut_angle),0.0 }); // normal to the plane of the cross section
      auto axis = file.create<typename Schema::IfcDirection>().initialize({ 0,0,1 }); // up
      auto placement = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde, axis, rd);
      cross_section_positions.push_back(placement);

      for (IndexType shapeIdx = 0; shapeIdx < nShapesPerBarrier; shapeIdx++)
      {
         CComPtr<ICompositeShapeItem> shape_item;
         composite->get_Item(shapeIdx, &shape_item);

         CComPtr<IShape> shape;
         shape_item->get_Shape(&shape);

         auto polyline = CreatePolyline<Schema>(file, shape, options); // the shape is cut along the skewed cut line
         if (polyline)
         {
            std::ostringstream os;
            os << (tbOrientation == pgsTypes::tboLeft ? "Left" : "Right") << " Barrier";
            if (1 < nShapesPerBarrier)
               os << " Shape " << shapeIdx;

            auto shape_perimeter = file.create<typename Schema::IfcArbitraryClosedProfileDef>().initialize(Schema::IfcProfileTypeEnum::IfcProfileType_AREA, os.str(), polyline);
            cross_sections[shapeIdx].push_back(shape_perimeter);
         }
      } // next shape
   } // next section

   std::vector<typename Schema::IfcRepresentationItem> representation_items;
   for (IndexType shapeIdx = 0; shapeIdx < nShapesPerBarrier; shapeIdx++)
   {
      if (0 < cross_sections[shapeIdx].size())
      {
         auto sectioned_solid = file.create<typename Schema::IfcSectionedSolidHorizontal>().initialize(directrix, cross_sections[shapeIdx], cross_section_positions);
         representation_items.push_back(sectioned_solid);

      }
   }

   if (0 < representation_items.size())
   {
      auto alignment = file.getSingle<typename Schema::IfcAlignment>();
      auto barrier_placement = alignment.ObjectPlacement();


      std::vector<typename Schema::IfcRepresentation> shape_representation_list;
      auto shape_representation = file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("AdvancedSweptSolid"), representation_items);
      shape_representation_list.push_back(shape_representation);
      StyleShapeRepresentation<Schema>(file, shape_representation, GetSurfaceStyle<Schema>(file, "Barrier", BARRIER_FILL_COLOR));
      auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);


      barrier.setObjectPlacement(barrier_placement);
      barrier.setRepresentation(product_definition_shape);
   }
}

// The unit vector along CL Pier, positive to the right (looking ahead on station). IBridge::GetPierDirection is the
// pier line's direction, which points to the left. The pier line's left and right points can't be used: they're the
// same point when the pier line's length is zero (e.g. Duckabush_1.spl in PGSplice's regression tests).
inline WBFL::Geometry::Vector3d GetPierRightDirection(std::shared_ptr<IBridge> pBridge, PierIndexType pierIdx)
{
   CComPtr<IDirection> pier_direction;
   pBridge->GetPierDirection(pierIdx, &pier_direction);
   Float64 dir;
   pier_direction->get_Value(&dir);
   return WBFL::Geometry::Vector3d(-cos(dir), -sin(dir), 0.0);
}

// The erection towers of a PGSplice bridge: an IfcBridgePart (USERDEFINED, ObjectType ERECTION_TOWER, the table's
// erection_tower role) for each temporary support that's an erection tower, positioned by a referent at its station like
// a pier. Strongbacks aren't modeled: the import assumes one at a closure joint that isn't over a pier or an erection
// tower (devdocs/PGSplicePlan.md, Q3). usBridge has no class for temporary supports (a shortcoming noted in the plan)
template <typename Schema>
std::vector<typename Schema::IfcObjectDefinition> CreateErectionTowers(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options)
{
   USES_CONVERSION;
   std::vector<typename Schema::IfcObjectDefinition> towers;

   GET_IFACE2(pBroker, IBridge, pBridge);
   SupportIndexType nTemporarySupports = pBridge->GetTemporarySupportCount();
   if (nTemporarySupports == 0)
      return towers;

   GET_IFACE2(pBroker, IEAFDisplayUnits, pDisplayUnits);
   auto station_format = pDisplayUnits->GetStationFormat();

   Float64 startStation, startElevation, startGrade;
   GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);
   auto directrix = GetAlignmentDirectrix(file, options);
   auto alignment = file.getSingle<typename Schema::IfcAlignment>();

   GET_IFACE2(pBroker, IRoadway, pAlignment);
   for (SupportIndexType tsIdx = 0; tsIdx < nTemporarySupports; tsIdx++)
   {
      if (pBridge->GetTemporarySupportType(tsIdx) != pgsTypes::ErectionTower)
         continue;

      std::ostringstream os;
      os << "Erection Tower " << LABEL_TEMPORARY_SUPPORT(tsIdx); // PGSplice's temporary support number
      std::string name = os.str();
      auto tower = file.create<typename Schema::IfcBridgePart>().initialize(ifcopenshell::global_id(), {}, name, std::nullopt, std::string("ERECTION_TOWER"), {}, {}, std::nullopt,
         Schema::IfcElementCompositionEnum::IfcElementComposition_ELEMENT,
         Schema::IfcFacilityUsageEnum::IfcFacilityUsage_VERTICAL,
         Schema::IfcBridgePartTypeEnum::IfcBridgePartType_USERDEFINED);
      if (options.classify)
         Classify<Schema>(file, ElementKind::ErectionTower, tower, options);

      // positioned like a pier: x along the CL of the temporary support, z up
      Float64 station = pBridge->GetTemporarySupportStation(tsIdx);
      auto point_on_alignment = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(
         file.create<typename Schema::IfcLengthMeasure>().initialize(station - startStation),
         std::nullopt, std::nullopt, std::nullopt,
         directrix);
      CComPtr<IDirection> ts_direction;
      pBridge->GetTemporarySupportDirection(tsIdx, &ts_direction);
      Float64 dir;
      ts_direction->get_Value(&dir);
      WBFL::Geometry::Vector3d x_dir(cos(dir), sin(dir), 0.0);
      WBFL::Geometry::Vector3d z_dir(0, 0, 1);
      auto relative_placement = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(point_on_alignment,
         file.create<typename Schema::IfcDirection>().initialize({ z_dir.X(), z_dir.Y(), z_dir.Z() }),
         file.create<typename Schema::IfcDirection>().initialize({ x_dir.X(), x_dir.Y(), x_dir.Z() }));
      CComPtr<IPoint2d> ts_point;
      pAlignment->GetPoint(station, 0.0, nullptr, pgsTypes::pcGlobal, &ts_point);
      Float64 x, y;
      ts_point->Location(&x, &y);
      Float64 z = pAlignment->GetElevation(station, 0.0);
      auto fallback_placement = file.addPlacement3d(x, y, z, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
      auto referent_placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, relative_placement, fallback_placement);

      std::ostringstream os_referent;
      os_referent << "Station " << T2A(WBFL::COGO::Station(station).AsString(station_format).c_str()) << " " << name;
      auto referent = CreatePositioningReferent<Schema>(file, alignment, os_referent.str(), station, referent_placement);
      file.addRelatedObject<typename Schema::IfcRelPositions>(referent, tower);

      towers.push_back(tower);
   }
   return towers;
}

template <typename Schema>
std::vector<typename Schema::IfcObjectDefinition> CreatePiers(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options)
{
   USES_CONVERSION;

   std::vector<typename Schema::IfcObjectDefinition> list_of_piers;

   GET_IFACE2(pBroker, IEAFDisplayUnits, pDisplayUnits);
   auto station_format = pDisplayUnits->GetStationFormat();

   // get stationing information
   Float64 startStation, startElevation, startGrade;
   auto startPoint = GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   auto directrix = GetAlignmentDirectrix(file, options);

   GET_IFACE2(pBroker, IBridge, pBridge);
   GET_IFACE2(pBroker, IRoadway, pAlignment);
   auto nPiers = pBridge->GetPierCount();
   for (IndexType pierIdx = 0; pierIdx < nPiers; pierIdx++)
   {
      std::string pier_name(T2A(LABEL_PIER_EX(pBridge->IsAbutment(pierIdx), pierIdx)));
      auto pier = file.create<typename Schema::IfcBridgePart>().initialize(ifcopenshell::global_id(), {}, pier_name, std::nullopt, std::nullopt, {}, {}, std::nullopt,
         Schema::IfcElementCompositionEnum::IfcElementComposition_ELEMENT,
         Schema::IfcFacilityUsageEnum::IfcFacilityUsage_VERTICAL,
         pBridge->IsAbutment(pierIdx) ? Schema::IfcBridgePartTypeEnum::IfcBridgePartType_ABUTMENT : Schema::IfcBridgePartTypeEnum::IfcBridgePartType_PIER);


      if (options.classify)
      {
         ElementKind role = pBridge->IsAbutment(pierIdx) ? ElementKind::Abutment : ElementKind::Pier;
         Classify<Schema>(file, role, pier, options);

         ExportContext context{ pBroker, &options };
         context.pier = pierIdx;
         WritePropertySets<Schema>(file, role, pier, context);
      }

      std::ostringstream os;
      os << "Foundation at " << pier_name; // name is not required, but is specified in AASHTO IDS
      auto foundation = file.create<typename Schema::IfcBridgePart>().initialize(ifcopenshell::global_id(), {}, os.str(), std::nullopt, std::nullopt, {}, {}, std::nullopt,
         Schema::IfcElementCompositionEnum::IfcElementComposition_PARTIAL,
         Schema::IfcFacilityUsageEnum::IfcFacilityUsage_VERTICAL,
         Schema::IfcBridgePartTypeEnum::IfcBridgePartType_FOUNDATION);

      if (options.classify)
      {
         Classify<Schema>(file, ElementKind::Foundation, foundation, options);

         ExportContext context{ pBroker, &options };
         context.pier = pierIdx;
         WritePropertySets<Schema>(file, ElementKind::Foundation, foundation, context);
      }

      std::vector<typename Schema::IfcObjectDefinition> list_of_foundations;
      list_of_foundations.push_back(foundation);

      // IfcBridgePart::PIER <-> IfcRelAggregates <-> IfcBridgePart::FOUNDATION
      auto rel_aggregates = file.create<typename Schema::IfcRelAggregates>().initialize(ifcopenshell::global_id(), {}, std::string("Foundation is an aggregate component of pier"), std::nullopt, pier, list_of_foundations);


      //if (options.include_work_plan)
      //{
      //   // related the Stage 1 construction task to the pier product
      //   auto task = GetStage1Task(file, pBroker, options);
      //   AssignTaskToProduct(task, pier, file, pBroker, options);
      //}

      // referent position
      auto pierStation = pBridge->GetPierStation(pierIdx);

      auto point_on_alignment = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(
         file.create<typename Schema::IfcLengthMeasure>().initialize(pierStation - startStation),
         std::nullopt, std::nullopt, std::nullopt,
         directrix);
      // the local x-axis is along the CL pier (IBridge::GetPierDirection), so the placement carries the pier skew.
      // the z-axis is up.
      CComPtr<IDirection> pier_direction;
      pBridge->GetPierDirection(pierIdx, &pier_direction);
      Float64 dir;
      pier_direction->get_Value(&dir);
      WBFL::Geometry::Vector3d x_dir(cos(dir), sin(dir), 0.0);
      WBFL::Geometry::Vector3d z_dir(0, 0, 1);

      auto relative_placement = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(point_on_alignment,
         file.create<typename Schema::IfcDirection>().initialize({ z_dir.X(), z_dir.Y(), z_dir.Z() }),
         file.create<typename Schema::IfcDirection>().initialize({ x_dir.X(), x_dir.Y(), x_dir.Z() }));
      CComPtr<IPoint2d> pier_point;
      pAlignment->GetPoint(pierStation, 0.0, nullptr, pgsTypes::pcGlobal, &pier_point);
      Float64 x, y;
      pier_point->Location(&x, &y);
      Float64 z = pAlignment->GetElevation(pierStation, 0.0);
      auto fallback_placement = file.addPlacement3d(x, y, z, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
      auto referent_placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, relative_placement, fallback_placement);

      // create referent to semantically position the pier and foundation.
      std::ostringstream os2;
      os2 << "Station " << T2A(WBFL::COGO::Station(pierStation).AsString(station_format).c_str()) << " " << T2A(LABEL_PIER_EX(pBridge->IsAbutment(pierIdx), pierIdx));
      auto alignment = file.getSingle<typename Schema::IfcAlignment>();
      auto referent = CreatePositioningReferent<Schema>(file, alignment, os2.str(), pierStation, referent_placement);

      // IfcReferent <-> IfcRelPositions <-> IfcBridgePart::PIER,FOUNDATION
      // Without providing geometry, this is how the pier and foundation are positioned - referent informs on the position of the products it positions
      file.addRelatedObject<typename Schema::IfcRelPositions>(referent, pier);
      file.addRelatedObject<typename Schema::IfcRelPositions>(referent, foundation);

      if (pierIdx == 0 || pierIdx == nPiers - 1)
      {
         auto bridge = file.getSingle<typename Schema::IfcBridge>();
         file.addRelatedObject<typename Schema::IfcRelPositions>(referent, bridge);
      }

      // This code creates a custom property set for girder spacing. This is a PGSuper-specific property. 
      // Girder spacing can be determined from the model geometry, so we don't need to save it in a custom property set
      //std::vector<typename Schema::IfcProperty> spacing_property;
      //if ( 0 < pierIdx )
      //{
      //   std::vector<typename Schema::IfcValue> list;

      //   auto spacing = pBridge->GetGirderSpacing(pierIdx, pgsTypes::PierFaceType::Back, pgsTypes::MeasurementLocation::AtCenterlineBearing, pgsTypes::MeasurementType::NormalToItem);
      //   for (auto s : spacing)
      //   {
      //      list.push_back(file.create<typename Schema::IfcLengthMeasure>().initialize(s));
      //   }
      //   spacing_property.push_back(file.create<typename Schema::IfcPropertyListValue>().initialize(std::string("Back_Spacing"), std::nullopt, list, {}));
      //}

      //if (pierIdx < nPiers - 1)
      //{
      //   std::vector<typename Schema::IfcValue> list;

      //   auto spacing = pBridge->GetGirderSpacing(pierIdx, pgsTypes::PierFaceType::Ahead, pgsTypes::MeasurementLocation::AtCenterlineBearing, pgsTypes::MeasurementType::NormalToItem);
      //   for (auto s : spacing)
      //   {
      //      list.push_back(file.create<typename Schema::IfcLengthMeasure>().initialize(s));
      //   }
      //   spacing_property.push_back(file.create<typename Schema::IfcPropertyListValue>().initialize(std::string("Ahead_Spacing"), std::nullopt, list, {}));
      //}
      //auto pset_spacing = file.create<typename Schema::IfcPropertySet>().initialize(ifcopenshell::global_id(), {}, std::string("pgsSpacing"), std::nullopt, spacing_property);
      //
      //std::vector<typename Schema::IfcObjectDefinition> piers;
      //piers.push_back(pier);
      //rel_defines_by_properties = file.create<typename Schema::IfcRelDefinesByProperties>().initialize(ifcopenshell::global_id(), {}, std::string("Relates girder spacing property set to pier"), std::nullopt, piers, pset_spacing);
      //file.addEntity(rel_defines_by_properties);


      list_of_piers.push_back(pier);

      RecordExportedElement<Schema>([&](auto& elements) { elements.piers[pierIdx] = pier; });
      CallExportHook<Schema>("OnPier", &IfcExport::IHooks::OnPier, pierIdx, pier);
   }

   return list_of_piers;
}

// Returns the faces of a pier that have a bearing line - same as the Bearing Seat Elevations report
std::vector<pgsTypes::PierFaceType> GetBearingLineFaces(std::shared_ptr<WBFL::EAF::Broker> pBroker, PierIndexType pierIdx)
{
   GET_IFACE2(pBroker, IBridge, pBridge);
   auto nPiers = pBridge->GetPierCount();
   if (pierIdx == 0)
      return { pgsTypes::Ahead };
   else if (pierIdx == nPiers - 1)
      return { pgsTypes::Back };
   else if (pBridge->IsInteriorPier(pierIdx))
      return { pgsTypes::Back }; // girder is continuous over the pier, there is a single bearing line
   else
      return { pgsTypes::Back, pgsTypes::Ahead };
}

// Creates IfcAnnotation::SURVEY points at the intersection of CL Bearing and CL Girder, at the bearing seat elevation
// (bottom of bearing = top of grout pad), for every girder on every bearing line. The survey annotations at a pier
// are contained in the pier's spatial structure.
// IfcBridgePart::PIER/ABUTMENT <-> IfcRelContainedInSpatialStructure <-> IfcAnnotation::SURVEY
//
// BearingSeatSurveyPoints::Individual - one IfcAnnotation per point
// Single Survey Point Linearly Placed (Concept Template 4.2.2.1.3)
// Each point is an IfcPointByDistanceExpression on the horizontal base curve of the alignment IfcGradientCurve with
// OffsetVertical equal to the bearing seat elevation - the same convention used for the girder segment IfcLinearPlacement.
// The base curve is used rather than the gradient curve because offsets from a gradient curve are measured perpendicular
// to its sloped tangent, not plumb, which would shift the point along the alignment by roughly offset x grade.
// When the alignment is modeled as a 3D IfcPolyline, distance along the curve is not horizontal stationing so there is
// no way to linearly place the points exactly. In that case, use Single Survey Point (Concept Template 4.2.2.1.2) with
// an IfcCartesianPoint.
//
// BearingSeatSurveyPoints::Set - one IfcAnnotation per pier
// Set Of Survey Points (Concept Template 4.2.2.1.1)
// All of the points at the pier are in a single IfcCartesianPointList3D. Point lists cannot be linearly placed so
// the coordinates are Cartesian. TagList identifies each point since properties can only be associated with the whole set.
template <typename Schema>
void CreateBearingSeatSurveyPoints(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const std::vector<typename Schema::IfcObjectDefinition>& list_of_piers)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridge, pBridge);
   GET_IFACE2(pBroker, IRoadway, pAlignment);
   GET_IFACE2(pBroker, IEAFDisplayUnits, pDisplayUnits);
   auto station_format = pDisplayUnits->GetStationFormat();

   Float64 startStation, startElevation, startGrade;
   GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   typename Schema::IfcCurve basis_curve = {};
   if (auto gc = GetAlignmentDirectrix(file, options).template as<typename Schema::IfcGradientCurve>())
   {
      basis_curve = gc.BaseCurve();
   }

   // point geometry is defined in the same coordinate system as the alignment curves
   auto alignment = file.getSingle<typename Schema::IfcAlignment>();
   auto survey_point_placement = alignment.ObjectPlacement();

   auto geometric_representation_context = file.getRepresentationContext(std::string("Model")); // creates the representation context if it doesn't already exist
   auto annotation_model_representation_subcontext = file.create<typename Schema::IfcGeometricRepresentationSubContext>().initialize(std::string("Annotation"), std::string("Model"), geometric_representation_context, std::nullopt, Schema::IfcGeometricProjectionEnum::IfcGeometricProjection_MODEL_VIEW, std::nullopt);

   auto create_annotation = [&](const std::string& name, const std::string& description, typename Schema::IfcRepresentationItem item)
   {
      std::vector<typename Schema::IfcRepresentationItem> representation_items;
      representation_items.push_back(item);
      std::vector<typename Schema::IfcRepresentation> shape_representation_list;
      shape_representation_list.push_back(file.create<typename Schema::IfcShapeRepresentation>().initialize(annotation_model_representation_subcontext, std::string("Annotation"), std::string("Point"), representation_items));
      auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);

      return file.create<typename Schema::IfcAnnotation>().initialize(ifcopenshell::global_id(), {}, name, description, std::nullopt,
         survey_point_placement, product_definition_shape, Schema::IfcAnnotationTypeEnum::IfcAnnotationType_SURVEY);
   };

   auto nPiers = pBridge->GetPierCount();
   CHECK(list_of_piers.size() == nPiers);
   for (PierIndexType pierIdx = 0; pierIdx < nPiers; pierIdx++)
   {
      std::string pier_name(T2A(LABEL_PIER_EX(pBridge->IsAbutment(pierIdx), pierIdx)));
      auto pier = list_of_piers[pierIdx].template as<typename Schema::IfcBridgePart>();

      auto faces = GetBearingLineFaces(pBroker, pierIdx);

      std::vector<std::vector<double>> set_coordinates;
      std::vector<std::string> set_tags;
      for (auto face : faces)
      {
         // bIgnoreUnrecoverableDeformations = false so the elevations match the Bearing Seat Elevations report
         auto vElevDetails = pBridge->GetBearingElevationDetails(pierIdx, face, ALL_GIRDERS, !options.include_analysis_values); // with deformations, an analysis (see include_analysis_values)
         for (const auto& elevDetails : vElevDetails)
         {
            // only want the CL Girder value, not the individual bearings when there are multiple bearings per girder
            if (elevDetails.BearingIdx != IBridge::sbiCLValue && elevDetails.BearingIdx != IBridge::sbiSingleBearingValue)
               continue;

            std::ostringstream os;
            os << pier_name;
            if (faces.size() == 2) os << (face == pgsTypes::Back ? " Back" : " Ahead");
            os << ", Girder " << T2A(LABEL_GIRDER(elevDetails.GirderKey.girderIndex));

            // offset is measured normal to the alignment (a nullptr direction would measure it along the X axis)
            CComPtr<IDirection> normal;
            pAlignment->GetBearingNormal(elevDetails.Station, &normal);
            CComPtr<IPoint2d> pnt;
            pAlignment->GetPoint(elevDetails.Station, elevDetails.Offset, normal, pgsTypes::pcGlobal, &pnt);
            Float64 x, y;
            pnt->Location(&x, &y);

            if (options.bearing_seat_survey_points == CIfcExportOptions::BearingSeatSurveyPoints::Set)
            {
               set_coordinates.push_back({ x, y, elevDetails.BrgSeatElevation });
               set_tags.push_back(os.str());
            }
            else
            {
               typename Schema::IfcRepresentationItem item;
               if (basis_curve)
               {
                  // per PGSuper, positive offset is to the right, per IFC, positive value is to the left.... use -offset
                  item = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(
                     file.create<typename Schema::IfcLengthMeasure>().initialize(elevDetails.Station - startStation),
                     -elevDetails.Offset, elevDetails.BrgSeatElevation, std::nullopt, basis_curve);
               }
               else
               {
                  item = file.create<typename Schema::IfcCartesianPoint>().initialize(std::vector<double>{x, y, elevDetails.BrgSeatElevation});
               }

               std::ostringstream os_description;
               os_description << "CL Bearing/CL Girder at bearing seat (bottom of bearing), Station " << T2A(WBFL::COGO::Station(elevDetails.Station).AsString(station_format).c_str());

               auto survey_point = create_annotation(os.str(), os_description.str(), item);
               file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(pier, survey_point);
            }
         }
      }

      if (!set_coordinates.empty())
      {
         // The set is placed at the intersection of the alignment and CL Pier with
         // x along CL Pier (positive to the right, same as PGSuper offsets), y normal to CL Pier (positive ahead on station), and z up.
         // The origin is at elevation 0.0 so the local z coordinate of each point is its bearing seat elevation.
         Float64 pierStation = pBridge->GetPierStation(pierIdx);

         WBFL::Geometry::Vector3d x_dir = GetPierRightDirection(pBridge, pierIdx);
         WBFL::Geometry::Vector3d z_dir(0, 0, 1);
         WBFL::Geometry::Vector3d y_dir = z_dir.Cross(x_dir);

         CComPtr<IPoint2d> pntOrigin;
         pAlignment->GetPoint(pierStation, 0.0, nullptr, pgsTypes::pcGlobal, &pntOrigin);
         Float64 ox, oy;
         pntOrigin->Location(&ox, &oy);

         for (auto& coordinate : set_coordinates)
         {
            WBFL::Geometry::Vector3d d(coordinate[0] - ox, coordinate[1] - oy, 0.0);
            coordinate[0] = d.Dot(x_dir);
            coordinate[1] = d.Dot(y_dir);
         }

         typename Schema::IfcObjectPlacement set_placement;
         if (basis_curve)
         {
            auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(pierStation - startStation), std::nullopt, std::nullopt, std::nullopt, basis_curve);
            auto a2pl = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde,
               file.create<typename Schema::IfcDirection>().initialize({ z_dir.X(), z_dir.Y(), z_dir.Z() }),
               file.create<typename Schema::IfcDirection>().initialize({ x_dir.X(), x_dir.Y(), x_dir.Z() }));
            auto fallback_placement = file.addPlacement3d(ox, oy, 0.0, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
            set_placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, a2pl, fallback_placement);
         }
         else
         {
            set_placement = file.addLocalPlacement({}, ox, oy, 0.0, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
         }

         std::ostringstream os;
         os << "Bearing Seats at " << pier_name;
         auto point_list = file.create<typename Schema::IfcCartesianPointList3D>().initialize(set_coordinates, set_tags);
         auto survey_point_set = create_annotation(os.str(), std::string("Bearing seat (bottom of bearing) survey points at CL Bearing/CL Girder"), point_list);
         survey_point_set.setObjectPlacement(set_placement);
         file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(pier, survey_point_set);
      }
   }
}

#define NUM_ROUND_BEARING_SIDES 24 // number of sides of the polygon that approximates a round bearing

// Creates a closed IfcPolygonalFaceSet for a right prism with its base in the local XY plane at z = 0.
// plan_points are the (x,y) vertices of the base polygon in counter-clockwise order.
// Faces are oriented with outward normals (counter-clockwise when viewed from outside).
template <typename Schema>
typename Schema::IfcPolygonalFaceSet CreatePrismFaceSet(hierarchy_helper<Schema>& file, const std::vector<std::pair<Float64, Float64>>& plan_points, Float64 height)
{
   int64_t n = (int64_t)plan_points.size();

   // points 1..n are the bottom, n+1..2n are the top
   std::vector<std::vector<double>> point_list;
   for (const auto& [x, y] : plan_points) point_list.push_back({ x, y, 0.0 });
   for (const auto& [x, y] : plan_points) point_list.push_back({ x, y, height });
   auto coordinates = file.create<typename Schema::IfcCartesianPointList3D>().initialize(point_list, std::nullopt);

   std::vector<typename Schema::IfcIndexedPolygonalFace> faces;

   std::vector<int64_t> bottom, top;
   for (int64_t i = n; 1 <= i; i--) bottom.push_back(i); // clockwise when viewed from above so the normal points down
   for (int64_t i = 1; i <= n; i++) top.push_back(n + i);
   faces.push_back(file.create<typename Schema::IfcIndexedPolygonalFace>().initialize(bottom));
   faces.push_back(file.create<typename Schema::IfcIndexedPolygonalFace>().initialize(top));

   for (int64_t i = 1; i <= n; i++)
   {
      int64_t j = (i % n) + 1;
      faces.push_back(file.create<typename Schema::IfcIndexedPolygonalFace>().initialize(std::vector<int64_t>{ i, j, n + j, n + i }));
   }

   return file.create<typename Schema::IfcPolygonalFaceSet>().initialize(coordinates, true, faces, std::nullopt);
}

// Creates an IfcBearing::ELASTOMERIC for every bearing on every bearing line. The bearings at a pier
// are contained in the pier's spatial structure.
// IfcBridgePart::PIER/ABUTMENT <-> IfcRelContainedInSpatialStructure <-> IfcBearing::ELASTOMERIC
//
// The body representation is a plumb prism of the bearing plan shape (rectangle, or a polygon approximating a circle),
// from the bearing seat (bottom of bearing) up the bearing height, modeled as an IfcPolygonalFaceSet. Shim plates are not modeled. The bearing length is along the girder and
// the width is normal to the girder, the same as the Bridge Plan View.
// The placement origin is at the center of the bottom of the bearing, the same point as the individual bearing seat
// survey points, with the local x-axis along the girder. It is linearly placed on the horizontal base curve of the
// alignment IfcGradientCurve, the same as the survey points, unless the alignment is a 3D IfcPolyline or beams are
// locally placed.
template <typename Schema>
void CreateBearings(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const std::vector<typename Schema::IfcObjectDefinition>& list_of_piers, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridge, pBridge);
   GET_IFACE2(pBroker, IGirder, pGirder);
   GET_IFACE2(pBroker, IRoadway, pAlignment);
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   GET_IFACE2(pBroker, IEAFDisplayUnits, pDisplayUnits);
   auto station_format = pDisplayUnits->GetStationFormat();
   const CBridgeDescription2* pBridgeDesc = pIBridgeDesc->GetBridgeDescription();

   Float64 startStation, startElevation, startGrade;
   GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   typename Schema::IfcCurve basis_curve = {};
   if (options.beam_placement == CIfcExportOptions::BeamPlacement::Linear)
   {
      if (auto gc = GetAlignmentDirectrix(file, options).template as<typename Schema::IfcGradientCurve>())
      {
         basis_curve = gc.BaseCurve();
      }
   }

   std::vector<typename Schema::IfcDefinitionSelect> bearings;


   auto nPiers = pBridge->GetPierCount();
   CHECK(list_of_piers.size() == nPiers);
   for (PierIndexType pierIdx = 0; pierIdx < nPiers; pierIdx++)
   {
      std::string pier_name(T2A(LABEL_PIER_EX(pBridge->IsAbutment(pierIdx), pierIdx)));
      auto pier = list_of_piers[pierIdx].template as<typename Schema::IfcBridgePart>();
      const CPierData2* pPier = pBridgeDesc->GetPier(pierIdx);

      auto faces = GetBearingLineFaces(pBroker, pierIdx);
      for (auto face : faces)
      {
         // bIgnoreUnrecoverableDeformations = false so the elevations match the Bearing Seat Elevations report and the survey points
         auto vElevDetails = pBridge->GetBearingElevationDetails(pierIdx, face, ALL_GIRDERS, !options.include_analysis_values); // with deformations, an analysis (see include_analysis_values)
         for (const auto& elevDetails : vElevDetails)
         {
            // skip the CL Girder value when there are multiple bearings per girder. There isn't a bearing there.
            if (elevDetails.BearingIdx == IBridge::sbiCLValue)
               continue;

            const CBearingData2* pBearingData = pPier->GetBearingData(elevDetails.GirderKey.girderIndex, face);
            Float64 length = pBearingData->Length;
            Float64 width = pBearingData->Width;
            Float64 height = pBearingData->Height;
            if (length <= 0.0 || (pBearingData->Shape != bsRound && width <= 0.0) || height <= 0.0)
               continue; // can't make a solid

            std::ostringstream os;
            os << pier_name;
            if (faces.size() == 2) os << (face == pgsTypes::Back ? " Back" : " Ahead");
            os << ", Girder " << T2A(LABEL_GIRDER(elevDetails.GirderKey.girderIndex));
            if (elevDetails.BearingIdx != IBridge::sbiSingleBearingValue) os << ", Bearing " << (elevDetails.BearingIdx + 1);

            std::ostringstream os_description;
            os_description << "Elastomeric bearing, CL Bearing at Station " << T2A(WBFL::COGO::Station(elevDetails.Station).AsString(station_format).c_str());

            // representation - plan shape (counter-clockwise) extruded upwards from the bearing seat
            // IfcExtrudedAreaSolid, IfcRectangleProfileDef, and IfcCircleProfileDef are not in scope for the Alignment-based View (IFC431)
            // so the prism is modeled as a closed IfcPolygonalFaceSet
            std::vector<std::pair<Float64, Float64>> plan_points;
            if (pBearingData->Shape == bsRound)
            {
               for (IndexType i = 0; i < NUM_ROUND_BEARING_SIDES; i++)
               {
                  Float64 angle = TWO_PI * i / NUM_ROUND_BEARING_SIDES;
                  plan_points.emplace_back(0.5 * length * cos(angle), 0.5 * length * sin(angle));
               }
            }
            else
            {
               plan_points = { {-length / 2, -width / 2}, {length / 2, -width / 2}, {length / 2, width / 2}, {-length / 2, width / 2} };
            }

            auto solid = CreatePrismFaceSet<Schema>(file, plan_points, height);
            StyleRepresentationItem<Schema>(file, solid, GetSurfaceStyle<Schema>(file, "Bearing", BEARING_FILL_COLOR)); // one style shared by all the bearing solids, created with the first one (an unused style isn't referenced by a rooted entity, IFC106)

            std::vector<typename Schema::IfcRepresentationItem> representation_items;
            representation_items.push_back(solid);
            std::vector<typename Schema::IfcRepresentation> shape_representation_list;
            shape_representation_list.push_back(file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("Tessellation"), representation_items));
            auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);

            // placement - center of bottom of bearing, local x-axis along the girder, z-axis up
            CComPtr<IDirection> normal;
            pAlignment->GetBearingNormal(elevDetails.Station, &normal);
            CComPtr<IPoint2d> pnt;
            pAlignment->GetPoint(elevDetails.Station, elevDetails.Offset, normal, pgsTypes::pcGlobal, &pnt);
            Float64 x, y;
            pnt->Location(&x, &y);
            Float64 z = elevDetails.BrgSeatElevation;

            CSegmentKey segmentKey = pBridge->GetSegmentAtPier(pierIdx, elevDetails.GirderKey);
            CComPtr<IDirection> segment_direction;
            pGirder->GetSegmentDirection(segmentKey, &segment_direction);
            Float64 dir;
            segment_direction->get_Value(&dir);
            WBFL::Geometry::Vector3d x_dir(cos(dir), sin(dir), 0.0);
            WBFL::Geometry::Vector3d z_dir(0, 0, 1);

            typename Schema::IfcObjectPlacement bearing_placement;
            if (basis_curve)
            {
               // per PGSuper, positive offset is to the right, per IFC, positive value is to the left.... use -offset
               auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(elevDetails.Station - startStation), -elevDetails.Offset, z, std::nullopt, basis_curve);
               auto a2pl = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde,
                  file.create<typename Schema::IfcDirection>().initialize({ z_dir.X(), z_dir.Y(), z_dir.Z() }),
                  file.create<typename Schema::IfcDirection>().initialize({ x_dir.X(), x_dir.Y(), x_dir.Z() }));
               auto fallback_placement = file.addPlacement3d(x, y, z, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
               bearing_placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, a2pl, fallback_placement);
            }
            else
            {
               bearing_placement = file.addLocalPlacement({}, x, y, z, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
            }

            auto bearing = file.create<typename Schema::IfcBearing>().initialize(ifcopenshell::global_id(), {}, os.str(), os_description.str(), std::nullopt,
               bearing_placement, product_definition_shape, std::nullopt, Schema::IfcBearingTypeEnum::IfcBearingType_ELASTOMERIC);

            file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(pier, bearing);
            bearings.push_back(bearing);
            Identify(options, roundtrip_key::Bearings(GetSegmentID(pBroker, segmentKey), face == pgsTypes::Ahead ? pgsTypes::metStart : pgsTypes::metEnd), bearing);

            // property sets and classification from the mapping table
            ExportContext context{ pBroker, &options };
            context.pier = pierIdx;
            context.bearing = pBearingData;
            context.bearing_elevation = &elevDetails;
            Classify<Schema>(file, ElementKind::Bearing, bearing, options);
            WritePropertySets<Schema>(file, ElementKind::Bearing, bearing, context);

            CallExportHook<Schema>("OnBearing", &IfcExport::IHooks::OnBearing, pierIdx, face, elevDetails.GirderKey, bearing);
         }
      }
   }

   if (!bearings.empty())
   {
      auto material = GetElastomerMaterial<Schema>(file);
      file.create<typename Schema::IfcRelAssociatesMaterial>().initialize(ifcopenshell::global_id(), {}, std::string("Associates_Elastomer_to_Bearings"), std::nullopt, bearings, material);
   }
}

// A point on the top of a pier diaphragm: x along the CL pier and the top elevation
struct DiaphragmPoint { Float64 x; Float64 top; };

// Creates a closed IfcPolygonalFaceSet for a pier diaphragm in the local coordinates of its pier: x along the CL pier,
// y normal to it, z up. The diaphragm's top follows the points (sorted by x), its bottom is height below the top,
// and it extends from y0 to y1. The top, bottom, and sides are planar because the elevations only vary with x.
template <typename Schema>
typename Schema::IfcPolygonalFaceSet CreateDiaphragmFaceSet(hierarchy_helper<Schema>& file, const std::vector<DiaphragmPoint>& points, Float64 height, Float64 y0, Float64 y1)
{
   // four points at each x: bottom at y0, bottom at y1, top at y1, top at y0
   std::vector<std::vector<double>> point_list;
   for (const auto& p : points)
   {
      point_list.push_back({ p.x, y0, p.top - height });
      point_list.push_back({ p.x, y1, p.top - height });
      point_list.push_back({ p.x, y1, p.top });
      point_list.push_back({ p.x, y0, p.top });
   }
   auto coordinates = file.create<typename Schema::IfcCartesianPointList3D>().initialize(point_list, std::nullopt);

   // faces are counter-clockwise when viewed from outside
   std::vector<typename Schema::IfcIndexedPolygonalFace> faces;
   auto add_face = [&](std::vector<int64_t> indices) { faces.push_back(file.create<typename Schema::IfcIndexedPolygonalFace>().initialize(indices)); };
   int64_t n = (int64_t)points.size();
   add_face({ 1, 4, 3, 2 }); // end at the first point
   int64_t last = 4 * (n - 1);
   add_face({ last + 1, last + 2, last + 3, last + 4 }); // end at the last point
   for (int64_t i = 0; i < n - 1; i++)
   {
      int64_t a = 4 * i, b = 4 * (i + 1);
      add_face({ a + 1, a + 2, b + 2, b + 1 }); // bottom
      add_face({ a + 4, b + 4, b + 3, a + 3 }); // top
      add_face({ a + 1, b + 1, b + 4, a + 4 }); // y0 side
      add_face({ a + 2, a + 3, b + 3, b + 2 }); // y1 side
   }

   return file.create<typename Schema::IfcPolygonalFaceSet>().initialize(coordinates, true, faces, std::nullopt);
}

// Creates an IfcBeam::DIAPHRAGM for the pier diaphragms (PGSuper's connection diaphragms) at every pier and abutment.
// The diaphragms are contained in the superstructure, as usBridge's "Concrete Diaphragm" requires.
// IfcBridgePart::SUPERSTRUCTURE <-> IfcRelContainedInSpatialStructure <-> IfcBeam::DIAPHRAGM
//
// The diaphragms carry the boundary condition of the pier (decided 2026-10-23, see devdocs/IfcImportPlan.md, Phase 2):
// - Hinge and roller: one diaphragm for each pier face, centered on the CL bearings, as wide as the diaphragm width
//   (the width of the support, PGSuper's Technical Guide "Computing Pier Diaphragm Dimensions")
// - Continuous and integral: one diaphragm across the CL pier, from the back side width to the ahead side width
//   (measured from the CL pier). Integral connections are exported as continuous for now: the diaphragm isn't
//   extended down to the support, so the import can't tell them apart
// The height is down from the bottom of the slab. The diaphragm extends across the bridge from half the top width of the
// exterior girders outside of them. Its top follows the bottom of the slab at the girders, measured on the CL pier or CL bearing line.
// The placement is at the intersection of the alignment and the CL pier at elevation 0, with x along the CL pier
// (positive to the right), y normal to the CL pier (positive ahead on station), and z up, the same as the bearing seat survey point set.
// Returns the diaphragms (AssociateDiaphragmMaterial gives them their material)
template <typename Schema>
std::vector<typename Schema::IfcDefinitionSelect> CreatePierDiaphragms(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, typename Schema::IfcBridgePart superstructure, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridge, pBridge);
   GET_IFACE2(pBroker, IGirder, pGirder);
   GET_IFACE2(pBroker, IRoadway, pAlignment);
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   GET_IFACE2(pBroker, IMaterials, pMaterials);
   const CBridgeDescription2* pBridgeDesc = pIBridgeDesc->GetBridgeDescription();

   Float64 startStation, startElevation, startGrade;
   GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   typename Schema::IfcCurve basis_curve = {};
   if (options.beam_placement == CIfcExportOptions::BeamPlacement::Linear)
   {
      if (auto gc = GetAlignmentDirectrix(file, options).template as<typename Schema::IfcGradientCurve>())
      {
         basis_curve = gc.BaseCurve();
      }
   }

   std::vector<typename Schema::IfcDefinitionSelect> diaphragms;
   std::vector<typename Schema::IfcProduct> contained_diaphragms;

   auto nPiers = pBridge->GetPierCount();
   for (PierIndexType pierIdx = 0; pierIdx < nPiers; pierIdx++)
   {
      std::string pier_name(T2A(LABEL_PIER_EX(pBridge->IsAbutment(pierIdx), pierIdx)));
      const CPierData2* pPier = pBridgeDesc->GetPier(pierIdx);

      // local coordinate system of the pier
      Float64 pierStation = pBridge->GetPierStation(pierIdx);
      WBFL::Geometry::Vector3d x_dir = GetPierRightDirection(pBridge, pierIdx);
      WBFL::Geometry::Vector3d z_dir(0, 0, 1);
      WBFL::Geometry::Vector3d y_dir = z_dir.Cross(x_dir);

      CComPtr<IPoint2d> pntOrigin;
      pAlignment->GetPoint(pierStation, 0.0, nullptr, pgsTypes::pcGlobal, &pntOrigin);
      Float64 ox, oy;
      pntOrigin->Location(&ox, &oy);

      auto to_local = [&](IPoint2d* pnt) -> std::pair<Float64, Float64>
         {
            Float64 x, y;
            pnt->Location(&x, &y);
            WBFL::Geometry::Vector3d d(x - ox, y - oy, 0.0);
            return { d.Dot(x_dir), d.Dot(y_dir) };
         };

      // top of the diaphragm (bottom of the slab) at a local point
      auto top_elevation = [&](Float64 x, Float64 y, Float64 slab_depth)
         {
            CComPtr<IPoint2d> pnt;
            pnt.CoCreateInstance(CLSID_Point2d);
            pnt->Move(ox + x * x_dir.X() + y * y_dir.X(), oy + x * x_dir.Y() + y * y_dir.Y());
            Float64 station, offset;
            pAlignment->GetStationAndOffset(pgsTypes::pcGlobal, pnt, &station, &offset);
            return pAlignment->GetElevation(station, offset) - slab_depth;
         };

      // a girder end at the pier: its point on the line the diaphragm follows, the slab depth there, and half the top width of the girder
      struct GirderPoint { Float64 x; Float64 y; Float64 slab_depth; Float64 half_width; };
      auto girder_point = [&](const CSegmentKey& segmentKey, pgsTypes::MemberEndType end, IPoint2d* pnt) -> GirderPoint
         {
            pgsPointOfInterest poi(segmentKey, end == pgsTypes::metStart ? 0.0 : pBridge->GetSegmentLength(segmentKey));
            auto [x, y] = to_local(pnt);
            return { x, y, pBridge->GetGrossSlabDepth(poi), pGirder->GetTopWidth(poi) / 2 };
         };

      // the diaphragm through the girder points, from half a top width outside of the exterior girders
      auto diaphragm_points = [&](std::vector<GirderPoint> girder_points, Float64 y)
         {
            std::sort(girder_points.begin(), girder_points.end(), [](const auto& a, const auto& b) {return a.x < b.x; });
            std::vector<DiaphragmPoint> points;
            const auto& first = girder_points.front();
            points.push_back({ first.x - first.half_width, top_elevation(first.x - first.half_width, y, first.slab_depth) });
            for (const auto& p : girder_points)
            {
               if (IsLE(p.x, points.back().x))
                  continue; // not past the previous point
               points.push_back({ p.x, top_elevation(p.x, y, p.slab_depth) });
            }
            const auto& last = girder_points.back();
            if (IsLT(points.back().x, last.x + last.half_width))
               points.push_back({ last.x + last.half_width, top_elevation(last.x + last.half_width, y, last.slab_depth) });
            return points;
         };

      // the girder ends on a pier face
      auto girder_ends = [&](pgsTypes::PierFaceType face)
         {
            std::vector<std::pair<CSegmentKey, pgsTypes::MemberEndType>> ends;
            GroupIndexType backGrpIdx, aheadGrpIdx;
            pBridge->GetGirderGroupIndex(pierIdx, &backGrpIdx, &aheadGrpIdx);
            GroupIndexType grpIdx = (face == pgsTypes::Back ? backGrpIdx : aheadGrpIdx);
            if (grpIdx == INVALID_INDEX)
               return ends;
            GirderIndexType nGirders = pBridge->GetGirderCount(grpIdx);
            for (GirderIndexType gdrIdx = 0; gdrIdx < nGirders; gdrIdx++)
            {
               CSegmentKey segmentKey = pBridge->GetSegmentAtPier(pierIdx, CGirderKey(grpIdx, gdrIdx));
               if (segmentKey.segmentIndex == INVALID_INDEX)
                  continue;
               ends.emplace_back(segmentKey, face == pgsTypes::Back ? pgsTypes::metEnd : pgsTypes::metStart);
            }
            return ends;
         };

      // a diaphragm at this pier: name suffix, points, height, and extent normal to the CL pier
      struct Diaphragm { std::string name; std::vector<DiaphragmPoint> points; Float64 height; Float64 y0; Float64 y1; };
      std::vector<Diaphragm> pier_diaphragms;

      // the CL girders at the CL bearings of a pier face, and the girder ends there
      auto bearing_points = [&](pgsTypes::PierFaceType face)
         {
            std::vector<std::tuple<CSegmentKey, pgsTypes::MemberEndType, CComPtr<IPoint2d>>> points;
            auto ends = girder_ends(face);
            auto vElevDetails = pBridge->GetBearingElevationDetails(pierIdx, face, ALL_GIRDERS, !options.include_analysis_values); // with deformations, an analysis (see include_analysis_values)
            for (const auto& elevDetails : vElevDetails)
            {
               if (elevDetails.BearingIdx != IBridge::sbiCLValue && elevDetails.BearingIdx != IBridge::sbiSingleBearingValue)
                  continue; // only the CL girder

               auto found = std::find_if(ends.begin(), ends.end(), [&elevDetails](const auto& e) {return e.first.girderIndex == elevDetails.GirderKey.girderIndex; });
               if (found == ends.end())
                  continue;

               CComPtr<IDirection> normal;
               pAlignment->GetBearingNormal(elevDetails.Station, &normal);
               CComPtr<IPoint2d> pnt;
               pAlignment->GetPoint(elevDetails.Station, elevDetails.Offset, normal, pgsTypes::pcGlobal, &pnt);
               points.emplace_back(found->first, found->second, pnt);
            }
            return points;
         };

      bool bContinuous = pPier->IsInteriorPier() || (pPier->IsBoundaryPier() && pPier->GetBoundaryConditionType() != pgsTypes::bctHinge && pPier->GetBoundaryConditionType() != pgsTypes::bctRoller);
      if (bContinuous)
      {
         // one diaphragm across the CL pier, through the intersections of the CL girders and the CL pier
         std::vector<GirderPoint> girder_points;
         Float64 y0 = 0, y1 = 0, height = 0;
         for (auto face : GetBearingLineFaces(pBroker, pierIdx))
         {
            auto points = bearing_points(face);
            if (points.empty())
               continue;

            Float64 W, H;
            pBridge->GetPierDiaphragmSize(pierIdx, face, &W, &H);
            (face == pgsTypes::Back ? y0 : y1) = (face == pgsTypes::Back ? -W : W);
            height = Max(height, H);

            for (const auto& [segmentKey, end, pnt] : points)
            {
               // along the CL girder from the CL bearing to the CL pier
               CComPtr<IDirection> segment_direction;
               pGirder->GetSegmentDirection(segmentKey, &segment_direction);
               Float64 dir;
               segment_direction->get_Value(&dir);
               WBFL::Geometry::Vector3d girder_dir(cos(dir), sin(dir), 0.0);
               Float64 dy = girder_dir.Dot(y_dir);
               auto p = girder_point(segmentKey, end, pnt);
               if (IsZero(dy))
                  continue; // girder parallel to the CL pier
               p.x -= p.y * girder_dir.Dot(x_dir) / dy;
               p.y = 0;
               girder_points.push_back(p);
            }
         }
         if (!girder_points.empty() && IsLT(y0, y1) && IsGT(0.0, height))
            pier_diaphragms.push_back({ "", diaphragm_points(girder_points, 0.0), height, y0, y1 });
      }
      else
      {
         // a diaphragm on each pier face, centered on the CL bearings
         auto faces = GetBearingLineFaces(pBroker, pierIdx);
         for (auto face : faces)
         {
            Float64 W, H;
            pBridge->GetPierDiaphragmSize(pierIdx, face, &W, &H);
            if (IsLE(W, 0.0) || IsLE(H, 0.0))
               continue;

            std::vector<GirderPoint> girder_points;
            for (const auto& [segmentKey, end, pnt] : bearing_points(face))
               girder_points.push_back(girder_point(segmentKey, end, pnt));
            if (girder_points.empty())
               continue;

            Float64 y = std::accumulate(girder_points.begin(), girder_points.end(), 0.0, [](Float64 sum, const auto& p) {return sum + p.y; }) / girder_points.size();
            std::string suffix = (faces.size() == 2 ? (face == pgsTypes::Back ? " Back" : " Ahead") : "");
            pier_diaphragms.push_back({ suffix, diaphragm_points(girder_points, y), H, y - W / 2, y + W / 2 });
         }
      }

      for (const auto& d : pier_diaphragms)
      {
         if (d.points.size() < 2)
            continue;

         auto solid = CreateDiaphragmFaceSet<Schema>(file, d.points, d.height, d.y0, d.y1);
         StyleRepresentationItem<Schema>(file, solid, GetSurfaceStyle<Schema>(file, "Diaphragm", DECK_FILL_COLOR)); // created with the first diaphragm, so a bridge without diaphragms has no unused style

         std::vector<typename Schema::IfcRepresentationItem> representation_items;
         representation_items.push_back(solid);
         std::vector<typename Schema::IfcRepresentation> shape_representation_list;
         shape_representation_list.push_back(file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("Tessellation"), representation_items));
         auto product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);

         typename Schema::IfcObjectPlacement placement;
         if (basis_curve)
         {
            auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(pierStation - startStation), std::nullopt, std::nullopt, std::nullopt, basis_curve);
            auto a2pl = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde,
               file.create<typename Schema::IfcDirection>().initialize({ z_dir.X(), z_dir.Y(), z_dir.Z() }),
               file.create<typename Schema::IfcDirection>().initialize({ x_dir.X(), x_dir.Y(), x_dir.Z() }));
            auto fallback_placement = file.addPlacement3d(ox, oy, 0.0, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
            placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, a2pl, fallback_placement);
         }
         else
         {
            placement = file.addLocalPlacement({}, ox, oy, 0.0, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
         }

         std::string name = pier_name + d.name + " Diaphragm";
         auto diaphragm = file.create<typename Schema::IfcBeam>().initialize(ifcopenshell::global_id(), {}, name, std::nullopt, std::nullopt,
            placement, product_definition_shape, std::nullopt, Schema::IfcBeamTypeEnum::IfcBeamType_DIAPHRAGM);

         diaphragms.push_back(diaphragm);
         contained_diaphragms.push_back(diaphragm);
         Identify(options, roundtrip_key::Diaphragms(pPier->GetID()), diaphragm);

         ExportContext context{ pBroker, &options };
         context.pier = pierIdx;
         Classify<Schema>(file, ElementKind::Diaphragm, diaphragm, options);
         WritePropertySets<Schema>(file, ElementKind::Diaphragm, diaphragm, context);
      }
   }

   for (auto& diaphragm : contained_diaphragms)
      file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(superstructure, diaphragm);

   return diaphragms;
}

// A point of a girder outline in the vertical plane of an intermediate diaphragm: s along the diaphragm line, d down
// from the bottom of the slab
struct BaySidePoint { Float64 s; Float64 d; };

// The side of a girder's outline that faces a bay, from the bottom of the slab (d = 0) down to the bottom of the
// diaphragm (d = height): at each depth, the outline's largest s (bMax, the left girder's right side) or smallest s (the
// right girder's left side). Above the girder (the haunch), the side goes straight up from the outline's top corner toward
// the bay; below it, the outline's extreme at its bottom is used. Where the outline steps (e.g. the underside of a flange), there are two points at that depth. Works for any
// girder outline (I-beams, bulb tees, U-beams, boxes, ...). Empty if the outline isn't usable
std::vector<BaySidePoint> GetBaySide(const std::vector<BaySidePoint>& outline, Float64 height, bool bMax)
{
   const Float64 eps = 1.0e-6;
   if (outline.size() < 3)
      return {};
   auto [lo, hi] = std::minmax_element(outline.begin(), outline.end(), [](const auto& a, const auto& b) {return a.d < b.d; });
   Float64 dmin = lo->d, dmax = hi->d;
   if (IsLE(dmax - dmin, 2 * eps))
      return {};

   // the outline's corner toward the bay at the top of the girder (e.g. the tip of the top flange): the vertex of the top
   // half of the outline farthest toward the bay, the highest of those. Above it, the side is straight up from it. (The
   // highest point of the outline can be on the far side, since girders are turned to the roadway's cross slope)
   const BaySidePoint* corner = nullptr;
   for (const auto& p : outline)
   {
      if ((dmin + dmax) / 2 < p.d)
         continue;
      if (!corner || (bMax ? corner->s < p.s : p.s < corner->s) || (IsEqual(corner->s, p.s) && p.d < corner->d))
         corner = &p;
   }

   // the extreme s of the outline at a depth
   auto extreme = [&](Float64 d) -> std::optional<Float64>
      {
         if (d < corner->d)
            return corner->s;
         d = std::min(d, dmax - eps);
         std::optional<Float64> best;
         for (size_t i = 0; i < outline.size(); i++)
         {
            const auto& a = outline[i];
            const auto& b = outline[(i + 1) % outline.size()];
            if (a.d == b.d || d < std::min(a.d, b.d) || std::max(a.d, b.d) < d)
               continue; // a level edge is taken just above and below its depth
            Float64 s = a.s + (d - a.d) * (b.s - a.s) / (b.d - a.d);
            if (!best || (bMax ? *best < s : s < *best))
               best = s;
         }
         return best;
      };

   std::vector<Float64> levels{ 0.0, height };
   for (const auto& p : outline)
   {
      if (0.0 < p.d && p.d < height)
         levels.push_back(p.d);
   }
   std::sort(levels.begin(), levels.end());
   levels.erase(std::unique(levels.begin(), levels.end(), [](Float64 a, Float64 b) {return IsEqual(a, b); }), levels.end());

   std::vector<BaySidePoint> side;
   for (auto d : levels)
   {
      for (auto probe : { d - eps, d + eps }) // just above and just below the depth
      {
         if ((probe < 0.0) || (height < probe))
            continue;
         auto s = extreme(probe);
         if (!s)
            return {};
         if (side.empty() || !IsEqual(side.back().d, d) || !IsEqual(side.back().s, *s))
            side.push_back({ *s, d });
      }
   }
   return side;
}

// A closed IfcPolygonalFaceSet: a polygon in the x-z plane (counterclockwise with x to the right and z up), from y0 to y1
template <typename Schema>
typename Schema::IfcPolygonalFaceSet CreatePolygonPrismFaceSet(hierarchy_helper<Schema>& file, const std::vector<std::pair<Float64, Float64>>& polygon, Float64 y0, Float64 y1)
{
   std::vector<std::vector<double>> point_list;
   for (auto y : { y0, y1 })
   {
      for (const auto& [x, z] : polygon)
         point_list.push_back({ x, y, z });
   }
   auto coordinates = file.create<typename Schema::IfcCartesianPointList3D>().initialize(point_list, std::nullopt);

   // faces are counter-clockwise when viewed from outside
   std::vector<typename Schema::IfcIndexedPolygonalFace> faces;
   auto add_face = [&](std::vector<int64_t> indices) { faces.push_back(file.create<typename Schema::IfcIndexedPolygonalFace>().initialize(indices)); };
   int64_t n = (int64_t)polygon.size();
   std::vector<int64_t> face0, face1;
   for (int64_t i = 0; i < n; i++)
   {
      face0.push_back(i + 1);      // at y0, seen from -y: as the polygon
      face1.push_back(2 * n - i);  // at y1, seen from +y: reversed
   }
   add_face(face0);
   add_face(face1);
   for (int64_t i = 0; i < n; i++)
   {
      int64_t a = i + 1, b = (i + 1) % n + 1;
      add_face({ a, a + n, b + n, b }); // the side along the polygon's edge from a to b
   }

   return file.create<typename Schema::IfcPolygonalFaceSet>().initialize(coordinates, true, faces, std::nullopt);
}

// Creates an IfcBeam::DIAPHRAGM for each cast-in-place intermediate diaphragm (PGSuper's diaphragm layout rules of the
// girder library entries, IBridge::GetCastInPlaceDiaphragms), one for each bay of a span: PGSuper gives each girder the
// halves of its diaphragms in the bays on either side, which are paired by their position in the lists of the girders on
// either side of the bay, as PGSuper's Bridge Plan View pairs them. They're contained in the superstructure, like the pier
// diaphragms (usBridge's "Concrete Diaphragm"), with usBrPset_Diaphragm.DiaphragmType "Intermediate" (diaphragm.type).
//
// The diaphragm fills the bay along the line through the CL girders at the diaphragm locations (each measured along its
// girder, so skewed and flared girders are followed). Its top is the bottom of the slab (as the pier diaphragms' top,
// straight between the CL girders), its height is the rule's height down from there, and its thickness (the rule's,
// along the girders) is centered on the line. Its ends follow the girders: in the diaphragm's vertical plane, each end
// is the side of the girder's section outline that faces the bay (GetBaySide: the flange tips, the webs, ...; the
// girder solid's outline, GetGirderSectionShape, at its top chord elevation, with x across the girder stretched by the
// skew of the line). If the outlines can't be used, the ends are the web faces. The placement is at the right web face
// of the left girder at elevation 0, with x along the diaphragm, y to its left (ahead on station), and z up.
// Length (diaphragm.length) is from web face to web face, as PGSuper computes the diaphragm load (H*T*W), so the
// weight (diaphragm.net_weight) is PGSuper's load; the volume (diaphragm.net_volume) is the solid's.
// When the rule gives only the weight (the weight is input), the diaphragm has no representation: its placement locates
// it, and Qto_BeamBaseQuantities.NetWeight (diaphragm.net_weight) has its weight.
// Precast diaphragms (cast with the girder, IBridge::GetPrecastDiaphragms) aren't exported yet
template <typename Schema>
std::vector<typename Schema::IfcDefinitionSelect> CreateIntermediateDiaphragms(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, typename Schema::IfcBridgePart superstructure, typename Schema::IfcGeometricRepresentationSubContext pGeometricRepresentationSubContext)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridge, pBridge);
   GET_IFACE2(pBroker, IGirder, pGirder);
   GET_IFACE2(pBroker, IRoadway, pAlignment);
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   GET_IFACE2(pBroker, IPointOfInterest, pPoi);
   GET_IFACE2(pBroker, IMaterials, pMaterials);
   GET_IFACE2(pBroker, IIntervals, pIntervals);
   GET_IFACE2(pBroker, IShapes, pShapes);
   const CBridgeDescription2* pBridgeDesc = pIBridgeDesc->GetBridgeDescription();

   Float64 startStation, startElevation, startGrade;
   GetAlignmentStartPoint(pBroker, &startStation, &startElevation, &startGrade);

   typename Schema::IfcCurve basis_curve = {};
   if (options.beam_placement == CIfcExportOptions::BeamPlacement::Linear)
   {
      if (auto gc = GetAlignmentDirectrix(file, options).template as<typename Schema::IfcGradientCurve>())
      {
         basis_curve = gc.BaseCurve();
      }
   }

   // PGSuper's diaphragm loads: H*T*W times this density for computed weights (CGirderModelManager::GetIntermediateDiaphragmLoads)
   Float64 density = pMaterials->GetDiaphragmWeightDensity(pIntervals->GetCastIntermediateDiaphragmsInterval());
   Float64 g = WBFL::Units::System::GetGravitationalAcceleration();

   std::vector<typename Schema::IfcDefinitionSelect> diaphragms;
   std::vector<typename Schema::IfcProduct> contained_diaphragms;

   SpanIndexType nSpans = pBridge->GetSpanCount();
   for (SpanIndexType spanIdx = 0; spanIdx < nSpans; spanIdx++)
   {
      PierIDType startPierID = pBridgeDesc->GetPier(spanIdx)->GetID();
      GirderIndexType nGirders = pBridge->GetGirderCountBySpan(spanIdx);
      for (GirderIndexType gdrIdx = 0; gdrIdx + 1 < nGirders; gdrIdx++)
      {
         CSpanKey leftKey(spanIdx, gdrIdx), rightKey(spanIdx, gdrIdx + 1);
         auto left = pBridge->GetCastInPlaceDiaphragms(leftKey);
         auto right = pBridge->GetCastInPlaceDiaphragms(rightKey);
         if (left.size() != right.size())
         {
            std::_tostringstream os;
            os << _T("Span ") << LABEL_SPAN(spanIdx) << _T(": Girders ") << LABEL_GIRDER(gdrIdx) << _T(" and ") << LABEL_GIRDER(gdrIdx + 1)
               << _T(" have different numbers of intermediate diaphragms (") << left.size() << _T(" and ") << right.size() << _T("). The diaphragms between them aren't exported.");
            WBFL::System::Logger::Warning(os.str().c_str());
            continue;
         }

         for (IndexType i = 0; i < left.size(); i++)
         {
            const auto& dl = left[i];
            const auto& dr = right[i];
            if (IsZero(dl.W) || IsZero(dr.W))
               continue; // no width (PGSuper's Bridge Plan View doesn't draw it either)

            // the CL girders at the diaphragm, and the web faces toward the bay (offsets normal to the girder)
            auto poiLeft = pPoi->ConvertSpanPointToPoi(leftKey, dl.Location);
            auto poiRight = pPoi->ConvertSpanPointToPoi(rightKey, dr.Location);
            auto plan_point = [&](const pgsPointOfInterest& poi)
               {
                  CComPtr<IPoint2d> pnt;
                  pBridge->GetPoint(poi, pgsTypes::pcGlobal, &pnt);
                  Float64 x, y;
                  pnt->Location(&x, &y);
                  return WBFL::Geometry::Vector3d(x, y, 0.0);
               };
            auto right_normal = [&](const pgsPointOfInterest& poi)
               {
                  CComPtr<IDirection> direction;
                  pGirder->GetSegmentDirection(poi.GetSegmentKey(), &direction);
                  Float64 dir;
                  direction->get_Value(&dir);
                  return WBFL::Geometry::Vector3d(sin(dir), -cos(dir), 0.0);
               };
            auto web_face_offset = [&](const pgsPointOfInterest& poi, bool bRightFace)
               {
                  WebIndexType nWebs = pGirder->GetWebCount(poi.GetSegmentKey());
                  WebIndexType webIdx = (bRightFace ? nWebs - 1 : 0);
                  return fabs(pGirder->GetWebLocation(poi, webIdx)) + pGirder->GetWebThickness(poi, webIdx) / 2;
               };

            auto pL = plan_point(poiLeft);
            auto pR = plan_point(poiRight);
            auto line = pR - pL;
            Float64 cl_length = line.GetMagnitude();
            if (IsZero(cl_length))
               continue;
            auto x_dir = line.NormalizeBy();

            // along the line from each CL girder to its web face
            Float64 cosL = x_dir.Dot(right_normal(poiLeft));
            Float64 cosR = x_dir.Dot(right_normal(poiRight));
            if (IsLE(cosL, 0.0) || IsLE(cosR, 0.0))
               continue; // the line doesn't cross the girders (it can't, for girders on either side of a bay)
            Float64 sL = web_face_offset(poiLeft, true) / cosL;
            Float64 sR = web_face_offset(poiRight, false) / cosR;
            Float64 length = cl_length - sL - sR;
            if (IsLE(length, 0.0))
               continue;

            auto start = pL + x_dir.ScaleBy(sL);
            WBFL::Geometry::Vector3d z_dir(0, 0, 1);

            // the bottom of the slab at a point, below the girder at poi
            auto top_elevation = [&](const WBFL::Geometry::Vector3d& p, const pgsPointOfInterest& poi)
               {
                  CComPtr<IPoint2d> pnt;
                  pnt.CoCreateInstance(CLSID_Point2d);
                  pnt->Move(p.X(), p.Y());
                  Float64 station, offset;
                  pAlignment->GetStationAndOffset(pgsTypes::pcGlobal, pnt, &station, &offset);
                  return pAlignment->GetElevation(station, offset) - pBridge->GetGrossSlabDepth(poi);
               };

            // the halves of the girders on either side: computed from the dimensions, or a weight per length
            IntermediateDiaphragmDetails details;
            details.span = spanIdx;
            details.left_girder = gdrIdx;
            details.index = i;
            details.length = length;
            details.bGeometry = dl.m_bCompute || dr.m_bCompute;
            if (details.bGeometry)
            {
               // the computed halves give the dimensions (they're the same unless the girders use different library entries)
               Float64 n = (dl.m_bCompute ? 1 : 0) + (dr.m_bCompute ? 1 : 0);
               details.height = ((dl.m_bCompute ? dl.H : 0) + (dr.m_bCompute ? dr.H : 0)) / n;
               details.thickness = ((dl.m_bCompute ? dl.T : 0) + (dr.m_bCompute ? dr.T : 0)) / n;
               if (IsLE(details.height, 0.0) || IsLE(details.thickness, 0.0))
                  details.bGeometry = false;
            }
            auto half_mass = [&](const IntermediateDiaphragm& d)
               {
                  Float64 weight_per_length = (d.m_bCompute ? d.H * d.T * density * g : d.P / d.W); // P is the girder's total
                  return weight_per_length * length / 2 / g;
               };
            details.mass = half_mass(dl) + half_mass(dr);

            typename Schema::IfcProductDefinitionShape product_definition_shape;
            if (details.bGeometry)
            {
               // the diaphragm's vertical plane: s along the line from the left CL girder, d down from the bottom of the
               // slab, which is straight between the CL girders
               Float64 topL = top_elevation(pL, poiLeft);
               Float64 topR = top_elevation(pR, poiRight);
               auto slab_bottom = [&](Float64 s) { return topL + (topR - topL) * s / cl_length; };

               // a girder's section outline in the plane (s0: the CL girder, cosA: the line's angle to the girder's normal)
               auto outline = [&](const pgsPointOfInterest& poi, Float64 s0, Float64 cosA)
                  {
                     auto shape = GetGirderSectionShape(pShapes, poi, pIntervals->GetErectSegmentInterval(poi.GetSegmentKey()));
                     Float64 top = pGirder->GetTopGirderChordElevation(poi); // the top of the girder solid, as CreatePrecastSegment places it
                     CComPtr<IPoint2dCollection> points;
                     shape->get_PolyPoints(&points);
                     IndexType nPoints;
                     points->get_Count(&nPoints);
                     std::vector<BaySidePoint> outline_points;
                     for (IndexType p = 0; p < nPoints; p++)
                     {
                        CComPtr<IPoint2d> point;
                        points->get_Item(p, &point);
                        Float64 x, y;
                        point->Location(&x, &y);
                        Float64 s = s0 + x / cosA;
                        outline_points.push_back({ s, slab_bottom(s) - (top + y) });
                     }
                     return outline_points;
                  };
               auto left_side = GetBaySide(outline(poiLeft, 0.0, cosL), details.height, true);
               auto right_side = GetBaySide(outline(poiRight, cl_length, cosR), details.height, false);

               // the polygon, counterclockwise: down the left girder, up the right girder. The web faces if the outlines
               // can't be used (or they overlap)
               bool bOutlines = !left_side.empty() && !right_side.empty();
               if (bOutlines)
               {
                  Float64 left_max = std::max_element(left_side.begin(), left_side.end(), [](const auto& a, const auto& b) {return a.s < b.s; })->s;
                  Float64 right_min = std::min_element(right_side.begin(), right_side.end(), [](const auto& a, const auto& b) {return a.s < b.s; })->s;
                  bOutlines = IsLT(left_max, right_min);
               }
               if (!bOutlines)
               {
                  left_side = { {sL, 0.0}, {sL, details.height} };
                  right_side = { {cl_length - sR, 0.0}, {cl_length - sR, details.height} };
               }
               std::vector<BaySidePoint> plane(left_side.begin(), left_side.end());
               plane.insert(plane.end(), right_side.rbegin(), right_side.rend());

               // in the local coordinates of the placement (at the left web face, elevation 0), and the area
               std::vector<std::pair<Float64, Float64>> polygon;
               Float64 area = 0;
               for (size_t p = 0; p < plane.size(); p++)
               {
                  polygon.emplace_back(plane[p].s - sL, slab_bottom(plane[p].s) - plane[p].d);
                  const auto& a = plane[p];
                  const auto& b = plane[(p + 1) % plane.size()];
                  area += a.s * b.d - b.s * a.d;
               }
               details.volume = fabs(area) / 2 * details.thickness;

               auto solid = CreatePolygonPrismFaceSet<Schema>(file, polygon, -details.thickness / 2, details.thickness / 2);
               StyleRepresentationItem<Schema>(file, solid, GetSurfaceStyle<Schema>(file, "Diaphragm", DECK_FILL_COLOR));

               std::vector<typename Schema::IfcRepresentationItem> representation_items;
               representation_items.push_back(solid);
               std::vector<typename Schema::IfcRepresentation> shape_representation_list;
               shape_representation_list.push_back(file.create<typename Schema::IfcShapeRepresentation>().initialize(pGeometricRepresentationSubContext, std::string("Body"), std::string("Tessellation"), representation_items));
               product_definition_shape = file.create<typename Schema::IfcProductDefinitionShape>().initialize(std::nullopt, std::nullopt, shape_representation_list);
            }

            typename Schema::IfcObjectPlacement placement;
            if (basis_curve)
            {
               CComPtr<IPoint2d> pnt;
               pnt.CoCreateInstance(CLSID_Point2d);
               pnt->Move(start.X(), start.Y());
               Float64 station, offset;
               pAlignment->GetStationAndOffset(pgsTypes::pcGlobal, pnt, &station, &offset);

               // per PGSuper, positive offset is to the right, per IFC, positive value is to the left.... use -offset
               auto pde = file.create<typename Schema::IfcPointByDistanceExpression>().initialize(file.create<typename Schema::IfcLengthMeasure>().initialize(station - startStation), -offset, std::nullopt, std::nullopt, basis_curve);
               auto a2pl = file.create<typename Schema::IfcAxis2PlacementLinear>().initialize(pde,
                  file.create<typename Schema::IfcDirection>().initialize({ z_dir.X(), z_dir.Y(), z_dir.Z() }),
                  file.create<typename Schema::IfcDirection>().initialize({ x_dir.X(), x_dir.Y(), x_dir.Z() }));
               auto fallback_placement = file.addPlacement3d(start.X(), start.Y(), 0.0, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
               placement = file.create<typename Schema::IfcLinearPlacement>().initialize({}, a2pl, fallback_placement);
            }
            else
            {
               placement = file.addLocalPlacement({}, start.X(), start.Y(), 0.0, z_dir.X(), z_dir.Y(), z_dir.Z(), x_dir.X(), x_dir.Y(), x_dir.Z());
            }

            std::ostringstream os;
            os << "Span " << T2A(LABEL_SPAN(spanIdx)) << ", Girders " << T2A(LABEL_GIRDER(gdrIdx)) << "-" << T2A(LABEL_GIRDER(gdrIdx + 1)) << " Intermediate Diaphragm " << (i + 1);
            auto diaphragm = file.create<typename Schema::IfcBeam>().initialize(ifcopenshell::global_id(), {}, os.str(), std::nullopt, std::nullopt,
               placement, product_definition_shape, std::nullopt, Schema::IfcBeamTypeEnum::IfcBeamType_DIAPHRAGM);

            diaphragms.push_back(diaphragm);
            contained_diaphragms.push_back(diaphragm);
            Identify(options, roundtrip_key::IntermediateDiaphragms(startPierID), diaphragm);

            ExportContext context{ pBroker, &options };
            context.segment = poiLeft.GetSegmentKey(); // the bay's left girder
            context.span = spanIdx;  // the keys an export extension's diaphragm targets use (IfcExport::ExportContext)
            context.index = i;
            context.intermediate_diaphragm = &details;
            Classify<Schema>(file, ElementKind::Diaphragm, diaphragm, options);
            WritePropertySets<Schema>(file, ElementKind::Diaphragm, diaphragm, context);
         }
      }
   }

   for (auto& diaphragm : contained_diaphragms)
      file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(superstructure, diaphragm);

   return diaphragms;
}

// Associates the deck concrete with the diaphragms (PGSuper's diaphragm loads use it)
template <typename Schema>
void AssociateDiaphragmMaterial(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const std::vector<typename Schema::IfcDefinitionSelect>& diaphragms)
{
   if (diaphragms.empty())
      return;

   GET_IFACE2(pBroker, IMaterials, pMaterials);
   ExportContext context{ pBroker, &options };
   auto material = GetConcreteMaterial<Schema>(file, pBroker, options, pMaterials->GetDeckFc28(), pMaterials->GetDeckMaxAggrSize(), ElementKind::Diaphragm, context);
   file.create<typename Schema::IfcRelAssociatesMaterial>().initialize(ifcopenshell::global_id(), {}, std::string("Associates_Concrete_to_Diaphragms"), std::nullopt, diaphragms, material);
}

template <typename Schema>
typename Schema::IfcBeam CreatePrecastSegment(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const std::string& name,const CSegmentKey& segmentKey,typename Schema::IfcBeamType beam_type, RebarRelationshipBatch<Schema>& rebar_batch)
{
   auto beam = file.create<typename IfcSchema::IfcBeam>().initialize(
      ifcopenshell::global_id(),
      {}, // OwnerHistory
      name,  // Name
      std::nullopt, // Description
      std::nullopt, // ObjectType
      {},  // ObjectPlacement (will be provided in GetPrecastSegmentRepresentation)
      {},  // Representation (will be provided in GetPrecastSegmentRepresentation)
      std::nullopt, // Tag
      std::nullopt // PredefinedType (must not be used if defined in IfcBeamType)
   );

   file.addRelatedObject<typename Schema::IfcRelDefinesByType>(beam_type, beam);
   Identify(options, roundtrip_key::Girder(GetSegmentID(pBroker, segmentKey)), beam);

   auto body_model_representation_subcontext = file.getRepresentationSubContext(std::string("Body"), std::string("Model"));

   ReportSegmentProgress(pBroker, segmentKey, _T("geometry"));
   CreatePrecastSegmentRepresentation<Schema>(file, pBroker, options, segmentKey, beam, body_model_representation_subcontext);
   ReportSegmentProgress(pBroker, segmentKey, _T("materials"));
   CreatePrecastSegmentMaterials<Schema>(file, pBroker, options, segmentKey, beam);
   ReportSegmentProgress(pBroker, segmentKey, _T("strands"));
   CreatePrecastSegmentStrandRepresentation<Schema>(file, pBroker, options, segmentKey, beam, rebar_batch);
   ReportSegmentProgress(pBroker, segmentKey, _T("reinforcement"));
   CreatePrecastSegmentReinforcing<Schema>(file, pBroker, options, name, segmentKey, beam, rebar_batch);

   // Property sets and quantity sets from the mapping table. Their conditions decide which ones the options include.
   // Pset_ConcreteElementGeneral is attached to the IfcBeamType, but the StrengthClass property is beam
   // specific, so the beam gets its own Pset_ConcreteElementGeneral with it
   ExportContext context{ pBroker, &options };
   context.segment = segmentKey;
   Classify<Schema>(file, ElementKind::Girder, beam, options);
   WritePropertySets<Schema>(file, ElementKind::Girder, beam, context);

   RecordExportedElement<Schema>([&](auto& elements) { elements.segments[segmentKey] = beam; });
   CallExportHook<Schema>("OnSegment", &IfcExport::IHooks::OnSegment, segmentKey, beam);

   return beam;
}



template <typename Schema>
void CreateGirder(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, RebarRelationshipBatch<Schema>& rebar_batch)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   auto beam_type_name = pIBridgeDesc->GetGirder(options.girderKey)->GetGirderName();

   auto property_sets = CreateTypePropertySets<Schema>(file, ElementKind::Girder, ExportContext{ pBroker, &options });

   std::vector<typename Schema::IfcObjectDefinition> beam_object_definitions;
   auto beam_type = file.create<typename Schema::IfcBeamType>().initialize(
      ifcopenshell::global_id(),
      {}, // OwnerHistory
      std::string(T2A(beam_type_name)), // Name
      std::nullopt, // Description
      std::string("IfcBeam/BEAM"), // ApplicableOccurrence 
      property_sets, // HasPropertySets (properties common to all beams of this type)
      std::nullopt, // RepresentationMaps (representations common to all beams of this type)
      std::nullopt, // Tag
      std::nullopt, // ElementType (type name if PredefinedType is USERDEFINED)
      Schema::IfcBeamTypeEnum::IfcBeamType_BEAM
   );

   beam_object_definitions.push_back(beam_type);
   AssociateDocuments<Schema>(file, beam_object_definitions);

   CSegmentKey segmentKey(options.girderKey, 0);
   std::_tostringstream os;
   os << GIRDER_LABEL(options.girderKey);
   std::string girder_name(T2A(os.str().c_str()));

   auto beam = CreatePrecastSegment(file, pBroker, options, girder_name, segmentKey, beam_type, rebar_batch);
   if (options.segment_global_ids) (*options.segment_global_ids)[segmentKey] = beam.GlobalId();

   auto project = file.getSingle<typename Schema::IfcProject>();
   file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(project, beam);
}

template <typename Schema>
void CreateBridge(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, RebarRelationshipBatch<Schema>& rebar_batch)
{
   USES_CONVERSION;

   auto geometric_representation_context = file.getRepresentationContext(std::string("Model")); // creates the representation context if it doesn't already exist
   CHECK(geometric_representation_context);

   auto body_model_representation_subcontext = file.create<typename Schema::IfcGeometricRepresentationSubContext>().initialize(std::string("Body"), std::string("Model"), geometric_representation_context, std::nullopt, Schema::IfcGeometricProjectionEnum::IfcGeometricProjection_MODEL_VIEW, std::nullopt);



   // Define spatial structure
   // From IfcSite https://ifc43-docs.standards.buildingsmart.org/IFC/RELEASE/IFC4x3/HTML/lexical/IfcSite.htm
   // IfcProject <-> IfcRelAggregates <-> IfcSite <-> IfcRelAggregates <-> IfcBridge
   // InitializeFile sets up IfcProject <-> IfcRelAggregates <-> IfcSite



   // Create IfcBridge, which is an IfcSpatialStructureElement
   GET_IFACE2(pBroker, IProjectProperties, pProjectProperties);
   std::string bridge_name(T2A(pProjectProperties->GetBridgeName()));
   if (bridge_name.empty()) bridge_name = "Unnamed Bridge";

   auto bridge = file.create<typename Schema::IfcBridge>().initialize(ifcopenshell::global_id(), {}, bridge_name, std::nullopt, std::nullopt, {}, {}, std::nullopt, Schema::IfcElementCompositionEnum::IfcElementComposition_ELEMENT, Schema::IfcBridgeTypeEnum::IfcBridgeType_GIRDER);
   Identify(options, roundtrip_key::Bridge(), bridge);


   // classification and property sets for the bridge are created at the end of this function


   // Not to be used per usBridge IDM document.
   // create the assumed construction sequence and related it to the bridge
   //CreateAssumedConstructionSequence(file, pBroker, options); // must come after IfcBridge is created because this function looks up the bridge

   // create a list of bridges in the site
   std::vector<typename Schema::IfcObjectDefinition> list_of_bridges_in_the_site;
   list_of_bridges_in_the_site.push_back(bridge); // add the bridge to the list

   // aggregate the bridges with the side
   // IfcSite <-> IfcRelAggregates <-> IfcBridge
   auto site = file.getSingle<typename Schema::IfcSite>();
   auto rel_aggregates = file.create<typename Schema::IfcRelAggregates>().initialize(ifcopenshell::global_id(), {}, std::string("Bridges in the site"), std::nullopt, site, list_of_bridges_in_the_site);




   // Create top level spatial structure of bridge
   auto superstructure = file.create<typename Schema::IfcBridgePart>().initialize(ifcopenshell::global_id(), {}, std::string("Superstructure"), std::nullopt, std::nullopt, {}, {}, std::nullopt,
      Schema::IfcElementCompositionEnum::IfcElementComposition_COMPLEX,
      Schema::IfcFacilityUsageEnum::IfcFacilityUsage_VERTICAL,
      Schema::IfcBridgePartTypeEnum::IfcBridgePartType_SUPERSTRUCTURE);
   Identify(options, roundtrip_key::Superstructure(), superstructure);

   file.addRelatedObject<typename Schema::IfcRelAggregates>(bridge, superstructure);
   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::Superstructure, superstructure, options);

      WritePropertySets<Schema>(file, ElementKind::Superstructure, superstructure, ExportContext{ pBroker, &options });
   }

   auto substructure = file.create<typename Schema::IfcBridgePart>().initialize(ifcopenshell::global_id(), {}, std::string("Substructure"), std::nullopt, std::nullopt, {}, {}, std::nullopt,
      Schema::IfcElementCompositionEnum::IfcElementComposition_COMPLEX,
      Schema::IfcFacilityUsageEnum::IfcFacilityUsage_VERTICAL,
      Schema::IfcBridgePartTypeEnum::IfcBridgePartType_SUBSTRUCTURE);
   Identify(options, roundtrip_key::Substructure(), substructure);

   file.addRelatedObject<typename Schema::IfcRelAggregates>(bridge, substructure);
   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::Substructure, substructure, options);

      WritePropertySets<Schema>(file, ElementKind::Substructure, substructure, ExportContext{ pBroker, &options });
   }

   auto deck = file.create<typename Schema::IfcBridgePart>().initialize(ifcopenshell::global_id(), {}, std::string("Deck"), std::nullopt, std::nullopt, {}, {}, std::nullopt,
      Schema::IfcElementCompositionEnum::IfcElementComposition_ELEMENT,
      Schema::IfcFacilityUsageEnum::IfcFacilityUsage_LONGITUDINAL,
      Schema::IfcBridgePartTypeEnum::IfcBridgePartType_DECK);
   Identify(options, roundtrip_key::DeckPart(), deck);
   ReportProgress(pBroker, _T("Exporting the deck"));
   CreateSlab(file, pBroker, options, deck, body_model_representation_subcontext);

   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::DeckPart, deck, options);

      WritePropertySets<Schema>(file, ElementKind::DeckPart, deck, ExportContext{ pBroker, &options });
   }

   file.addRelatedObject<typename Schema::IfcRelAggregates>(superstructure, deck);

   RecordExportedElement<Schema>([&](auto& elements)
      {
         elements.bridge = bridge;
         elements.superstructure = superstructure;
         elements.substructure = substructure;
         elements.deck_part = deck;
      });
   CallExportHook<Schema>("OnBridgeParts", &IfcExport::IHooks::OnBridgeParts);

   // Create spatial structure of substructure
   // IfcBridgePart::SUBSTRUCTURE <-> IfcRelAggregates <-> IfcBridgePart::ABUTMENT, PIER
   ReportProgress(pBroker, _T("Exporting the piers"));
   auto list_of_piers = CreatePiers(file, pBroker, options);
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDescription);
   for (PierIndexType pierIdx = 0; pierIdx < list_of_piers.size(); pierIdx++)
   {
      file.addRelatedObject<typename Schema::IfcRelAggregates>(substructure, list_of_piers[pierIdx]);
      Identify(options, roundtrip_key::Pier(pIBridgeDescription->GetPier(pierIdx)->GetID()), list_of_piers[pierIdx]);
   }

   // PGSplice erection towers, in the substructure
   for (auto tower : CreateErectionTowers<Schema>(file, pBroker, options))
      file.addRelatedObject<typename Schema::IfcRelAggregates>(substructure, tower);

   if (options.bearing_seat_survey_points != CIfcExportOptions::BearingSeatSurveyPoints::None)
   {
      ReportProgress(pBroker, _T("Exporting the bearing seat elevations"));
      CreateBearingSeatSurveyPoints<Schema>(file, pBroker, options, list_of_piers);
   }

   ReportProgress(pBroker, _T("Exporting the bearings"));
   CreateBearings<Schema>(file, pBroker, options, list_of_piers, body_model_representation_subcontext);

   //if (options.include_work_plan)
   //{
   //   // related the Stage 1 construction task to the pier product
   //   auto task = GetStage3Task(file, pBroker, options);
   //   auto rel_contained_in_spatial_structures = deck->ContainsElements();
   //   for (auto& rel_contained_in_spatial_structure : *rel_contained_in_spatial_structures)
   //   {
   //      auto related_elements = rel_contained_in_spatial_structure->RelatedElements();
   //      for (auto& related_element : *related_elements)
   //      {
   //         AssignTaskToProduct(task, related_element, file, pBroker, options);
   //      }
   //   }
   //}


   // Add barriers to the spatial structure of the superstructure
   // IfcBridgePart::DECK <-> IfcRelContainedInSpatialStructure <-> IfcBarrier

#pragma Reminder("PGSUPER needs the concept of No Barrier - here we define a barrier product with no representation which says there is a barrier")
   typename Schema::IfcProduct left_barrier;
   left_barrier = file.create<typename Schema::IfcWall>().initialize(ifcopenshell::global_id(), {}, std::string("Left Barrier"), std::nullopt, std::string("BARRIER"), {}, {}, std::nullopt, Schema::IfcWallTypeEnum::IfcWallType_USERDEFINED);

   ReportProgress(pBroker, _T("Exporting the railing systems"));
   CreateBarrierSystemRepresentation(file, pBroker, options, pgsTypes::tboLeft, left_barrier, body_model_representation_subcontext);
   Identify(options, roundtrip_key::Barrier(pgsTypes::tboLeft), left_barrier);
   file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(deck, left_barrier);

   typename Schema::IfcProduct right_barrier;
   right_barrier = file.create<typename Schema::IfcWall>().initialize(ifcopenshell::global_id(), {}, std::string("Right Barrier"), std::nullopt, std::string("BARRIER"), {}, {}, std::nullopt, Schema::IfcWallTypeEnum::IfcWallType_USERDEFINED);

   CreateBarrierSystemRepresentation(file, pBroker, options, pgsTypes::tboRight, right_barrier, body_model_representation_subcontext);
   Identify(options, roundtrip_key::Barrier(pgsTypes::tboRight), right_barrier);
   file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(deck, right_barrier);

   std::vector<typename Schema::IfcObjectDefinition> barriers;
   barriers.push_back(left_barrier);
   barriers.push_back(right_barrier);

   ExportContext context{ pBroker, &options };

   // each barrier is made of its railing system's concrete. GetConcreteMaterial gives barriers (and a deck) with the same
   // concrete the same material
   GET_IFACE2(pBroker, IMaterials, pMaterials);
   for (auto [barrier, side] : { std::make_pair(left_barrier, pgsTypes::tboLeft), std::make_pair(right_barrier, pgsTypes::tboRight) })
   {
      const auto* pBridgeDesc = pIBridgeDescription->GetBridgeDescription();
      const auto* pRailing = (side == pgsTypes::tboLeft ? pBridgeDesc->GetLeftRailingSystem() : pBridgeDesc->GetRightRailingSystem());
      ExportContext barrier_context(context);
      barrier_context.barrier_side = side;
      auto material = GetConcreteMaterial<Schema>(file, pBroker, options, pMaterials->GetRailingSystemFc28(side), pRailing->Concrete.MaxAggregateSize, ElementKind::Barrier, barrier_context);
      std::vector<typename Schema::IfcDefinitionSelect> barrier_list{ barrier };
      file.create<typename Schema::IfcRelAssociatesMaterial>().initialize(ifcopenshell::global_id(), {}, std::nullopt, std::nullopt, barrier_list, material);
   }

   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::Barrier, left_barrier, options);
      Classify<Schema>(file, ElementKind::Barrier, right_barrier, options);

      // each barrier has its own property sets, because their values depend on the side (e.g. the barrier type)
      for (auto [barrier, side] : { std::make_pair(left_barrier, pgsTypes::tboLeft), std::make_pair(right_barrier, pgsTypes::tboRight) })
      {
         ExportContext barrier_context(context);
         barrier_context.barrier_side = side;
         WritePropertySets<Schema>(file, ElementKind::Barrier, barrier, barrier_context);
      }
   }

   for (const auto& barrier_side : { std::make_pair(left_barrier, pgsTypes::tboLeft), std::make_pair(right_barrier, pgsTypes::tboRight) })
   {
      auto barrier = barrier_side.first;
      auto side = barrier_side.second;
      RecordExportedElement<Schema>([&](auto& elements) { elements.barriers[side] = barrier; });
      CallExportHook<Schema>("OnBarrier", &IfcExport::IHooks::OnBarrier, side, barrier);
   }

   ReportProgress(pBroker, _T("Exporting the pier diaphragms"));
   auto diaphragms = CreatePierDiaphragms<Schema>(file, pBroker, options, superstructure, body_model_representation_subcontext);

   ReportProgress(pBroker, _T("Exporting the intermediate diaphragms"));
   auto intermediate_diaphragms = CreateIntermediateDiaphragms<Schema>(file, pBroker, options, superstructure, body_model_representation_subcontext);
   diaphragms.insert(diaphragms.end(), intermediate_diaphragms.begin(), intermediate_diaphragms.end());
   AssociateDiaphragmMaterial<Schema>(file, pBroker, options, diaphragms);



   //if (options.include_work_plan)
   //{
   //   // related the Stage 1 construction task to the pier product
   //   auto task = GetStage4Task(file, pBroker, options);
   //   AssignTaskToProduct(task, left_barrier, file, pBroker, options);
   //   AssignTaskToProduct(task, right_barrier, file, pBroker, options);
   //}

   // Add girders to the spatial structure of the superstructure
   // IfcBridgePart::SUPERSTRUCTURE <-> IfcRelContainedInSpatialStructure <-> IfcElementAssembly::GIRDER

   // define the common properties of the precast girder type
   // specifically, precast concrete is defined by Pset_ConcreteElementGeneral with AssemblyPlace=FACTORY, CastingMethod=PRECAST
   auto property_sets = CreateTypePropertySets<Schema>(file, ElementKind::Girder, ExportContext{ pBroker, &options });

   // The beam types follow the girders, not the document type: girders of more than one segment (PGSplice) share the
   // GIRDER_SEGMENT type, and single-segment girders (PGSuper, and PGSplice girders of one segment, e.g. a PGSplice
   // project imported from IFC) get a BEAM type for each girder name.
   bool bHasSplicedGirders = false;
   std::set<std::_tstring> beam_names;
   GET_IFACE2(pBroker, IBridgeDescription, pIBridgeDesc);
   GroupIndexType nGroups = pIBridgeDesc->GetGirderGroupCount();
   for (GroupIndexType grpIdx = 0; grpIdx < nGroups; grpIdx++)
   {
      GirderIndexType nGirders = pIBridgeDesc->GetGirderGroup(grpIdx)->GetGirderCount();
      for (GirderIndexType gdrIdx = 0; gdrIdx < nGirders; gdrIdx++)
      {
         auto pGirder = pIBridgeDesc->GetGirder(CGirderKey(grpIdx, gdrIdx));
         if (1 < pGirder->GetSegmentCount())
            bHasSplicedGirders = true;
         else
            beam_names.insert(pGirder->GetGirderName());
      }
   }

   std::map<std::_tstring, typename Schema::IfcBeamType> beam_types;
   if (bHasSplicedGirders)
   {
      auto beam_type = file.create<typename Schema::IfcBeamType>().initialize(
         ifcopenshell::global_id(),
         {}, // OwnerHistory
         std::string("Precast Girder Type"), // Name
         std::nullopt, // Description
         std::string("IfcBeam/BEAM"), // ApplicableOccurrence 
         property_sets, // HasPropertySets (properties common to all beams of this type)
         std::nullopt, // RepresentationMaps (representations common to all beams of this type)
         std::nullopt, // Tag
         std::nullopt, // ElementType (type name if PredefinedType is USERDEFINED)
         Schema::IfcBeamTypeEnum::IfcBeamType_GIRDER_SEGMENT
      );

      beam_types.insert(std::make_pair(_T("Spliced_Girder_Type"), beam_type));
   }

   if (!beam_names.empty())
   {
      std::vector<typename Schema::IfcObjectDefinition> beam_object_definitions;
      for (auto beam_name : beam_names)
      {
         auto beam_type = file.create<typename Schema::IfcBeamType>().initialize(
            ifcopenshell::global_id(),
            {}, // OwnerHistory
            std::string(T2A(beam_name.c_str())), // Name
            std::nullopt, // Description
            std::string("IfcBeam/BEAM"), // ApplicableOccurrence 
            property_sets, // HasPropertySets (properties common to all beams of this type)
            std::nullopt, // RepresentationMaps (representations common to all beams of this type)
            std::nullopt, // Tag
            std::nullopt, // ElementType (type name if PredefinedType is USERDEFINED)
            Schema::IfcBeamTypeEnum::IfcBeamType_BEAM
         );

         beam_object_definitions.push_back(beam_type);
         beam_types.insert(std::make_pair(beam_name, beam_type));
      }
      AssociateDocuments<Schema>(file, beam_object_definitions);
   }


   // build the beams
   std::vector<typename Schema::IfcObject> beam_objects;


   for (GroupIndexType grpIdx = 0; grpIdx < nGroups; grpIdx++)
   {
      GirderIndexType nGirders = pIBridgeDesc->GetGirderGroup(grpIdx)->GetGirderCount();
      for (GirderIndexType gdrIdx = 0; gdrIdx < nGirders; gdrIdx++)
      {
         std::_tostringstream os;
         os << GIRDER_LABEL(CGirderKey(grpIdx, gdrIdx));
         std::string girder_name(T2A(os.str().c_str()));

         SegmentIndexType nSegments = pIBridgeDesc->GetGirderGroup(grpIdx)->GetGirder(gdrIdx)->GetSegmentCount();

         typename Schema::IfcElementAssembly girder;
         if (1 < nSegments)
         {
            girder = file.create<typename Schema::IfcElementAssembly>().initialize(ifcopenshell::global_id(), {}, girder_name, std::nullopt, std::nullopt,
               {}/*ObjectPlacement - to be set in CreateGirderSegmentRepresentation*/,
               {}/*Representation - to be set in CreateGirderSegmentRepresentation*/,
               std::nullopt, Schema::IfcAssemblyPlaceEnum::IfcAssemblyPlace_SITE, Schema::IfcElementAssemblyTypeEnum::IfcElementAssemblyType_GIRDER);
            file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(superstructure, girder);
            if (options.classify)
            {
               Classify<Schema>(file, ElementKind::GirderAssembly, girder, options);
            }
         }


         //if (1 < nSegments && options.include_work_plan)
         //{
         //   // related the Stage 1 construction task to the girder product
         //   auto task = GetStage1Task(file, pBroker, options);
         //   AssignTaskToProduct(task, girder, file, pBroker, options);
         //}

         if (1 < nSegments)
         {
            std::vector<typename Schema::IfcObjectDefinition> list_of_girder_segments;
            for (SegmentIndexType segIdx = 0; segIdx < nSegments; segIdx++)
            {
               CSegmentKey segmentKey(grpIdx, gdrIdx, segIdx);
               std::ostringstream os_segment_name;
               os_segment_name << "Segment " << LABEL_SEGMENT(segIdx);
               auto segment_name = os_segment_name.str();

               auto beam_type = beam_types[_T("Spliced_Girder_Type")];
               auto beam = CreatePrecastSegment(file, pBroker, options, segment_name, segmentKey, beam_type, rebar_batch);
               if (options.segment_global_ids) (*options.segment_global_ids)[segmentKey] = beam.GlobalId();

               list_of_girder_segments.push_back(beam); // beams in this girder
               beam_objects.push_back(beam); // all beams

               if (segIdx < nSegments - 1)
               {
                  std::ostringstream os_closure_name;
                  os_closure_name << "Closure Joint " << LABEL_SEGMENT(segIdx);
                  auto closure_joint_name = os_closure_name.str();
                  auto closure_joint = file.create<typename IfcSchema::IfcBeam>().initialize(
                     ifcopenshell::global_id(),
                     {}, // OwnerHistory
                     closure_joint_name,
                     std::string("Cast in place concrete closure joint"),
                     std::string("CLOSUREJOINT"),
                     {},  // ObjectPlacement
                     {},  // Representation
                     std::nullopt, // Tag
                     std::nullopt // PredefinedType (must not be used if defined in IfcBeamType)
                  );

                  ReportSegmentProgress(pBroker, segmentKey, _T("closure joint"));
                  CreateClosureJointRepresentation<Schema>(file, pBroker, options, segmentKey, closure_joint, body_model_representation_subcontext);

                  // need to do this for each bar, stirrup, etc
                  //std::vector<typename Schema::IfcObjectDefinition> list_of_closure_joint_parts;

                  //auto longitudinal_rebar = file.create<typename Schema::IfcReinforcingBar>().initialize(ifcopenshell::global_id(), {}, std::string("longitudinal rebar"), std::nullopt,
                  //   std::nullopt, {}, {}, std::nullopt, std::nullopt/*steel grade*/, std::nullopt/*nominal diameter*/,
                  //   std::nullopt /*nominal area*/, std::nullopt/*bar length*/, Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_MAIN, Schema::IfcReinforcingBarSurfaceEnum::IfcReinforcingBarSurface_TEXTURED);
                  //
                  //list_of_closure_joint_parts.push_back(longitudinal_rebar);

                  //auto stirrups = file.create<typename Schema::IfcReinforcingBar>().initialize(ifcopenshell::global_id(), {}, std::string("stirrups"), std::nullopt,
                  //   std::nullopt, {}, {}, std::nullopt, std::nullopt/*steel grade*/, std::nullopt/*nominal diameter*/,
                  //   std::nullopt /*nominal area*/, std::nullopt/*bar length*/, Schema::IfcReinforcingBarTypeEnum::IfcReinforcingBarType_SHEAR, Schema::IfcReinforcingBarSurfaceEnum::IfcReinforcingBarSurface_TEXTURED);
                  //
                  //list_of_closure_joint_parts.push_back(stirrups);

                  //auto closure_joint_parts_aggregates = file.create<typename Schema::IfcRelAggregates>().initialize(ifcopenshell::global_id(), {}, std::string("cast in place closure joint parts"), std::nullopt, closure_joint, list_of_closure_joint_parts);
                  //


                  // Should do this in a IfcBeamType 
                  std::vector<typename Schema::IfcObjectDefinition> related_segments;
                  related_segments.push_back(closure_joint);

                  WritePropertySets<Schema>(file, ElementKind::ClosureJoint, related_segments, ExportContext{ pBroker, &options });

                  list_of_girder_segments.push_back(closure_joint);
               }
            } // next segment

            std::ostringstream os_relationship_name;
            os_relationship_name << "Elements of girder for Group " << LABEL_GROUP(grpIdx) << " Girder " << T2A(LABEL_GIRDER(gdrIdx));
            auto girder_aggregation_name = os_relationship_name.str();
            auto girder_aggregates = file.create<typename Schema::IfcRelAggregates>().initialize(ifcopenshell::global_id(), {}, girder_aggregation_name, std::nullopt, girder, list_of_girder_segments);

         }
         else
         {
            CSegmentKey segmentKey(grpIdx, gdrIdx, 0);
            std::_tostringstream os;
            os << GIRDER_LABEL(CGirderKey(grpIdx, gdrIdx));
            std::string girder_name(T2A(os.str().c_str()));

            auto beam_type = beam_types[pIBridgeDesc->GetGirder(segmentKey)->GetGirderName()];
            auto beam = CreatePrecastSegment(file, pBroker, options, girder_name, segmentKey, beam_type, rebar_batch);
            if (options.segment_global_ids) (*options.segment_global_ids)[segmentKey] = beam.GlobalId();

            beam_objects.push_back(beam); // all beams
            file.addRelatedObject<typename Schema::IfcRelContainedInSpatialStructure>(superstructure, beam);
         }
      } // next girder
   } // next group

   CallExportHook<Schema>("OnSuperstructureComplete", &IfcExport::IHooks::OnSuperstructureComplete);

   if (options.classify)
   {
      Classify<Schema>(file, ElementKind::Bridge, bridge, options);

      WritePropertySets<Schema>(file, ElementKind::Bridge, bridge, ExportContext{ pBroker, &options });
   }

   CallExportHook<Schema>("OnBridgeComplete", &IfcExport::IHooks::OnBridgeComplete);
 }

  template <typename Schema>
 void InitializeFile(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker, const CString& strFilePath)
 {
    USES_CONVERSION;

    int nPos = strFilePath.ReverseFind('\\');
    CString strFileName(strFilePath);
    if (nPos != -1)
    {
       strFileName = strFileName.Right(strFilePath.GetLength() - nPos - 1);
    }

    GET_IFACE2(pBroker, IProjectProperties, pProjectProperties);
    GET_IFACE2(pBroker, IVersionInfo, pVersionInfo);
    GET_IFACE2(pBroker, IDocumentType, pDocType);

    auto owner_history = file.addOwnerHistory();

    // See https://standards.buildingsmart.org/documents/Implementation/ImplementationGuide_IFCHeaderData_Version_1.0.2.pdf for details about required information
    file.header().file_name().setname(T2A(strFileName)); // filename without path
    std::vector<std::string> authors;
    authors.push_back(T2A(pProjectProperties->GetEngineer()));
    file.header().file_name().setauthor(authors);
    std::vector<std::string> organizations;
    organizations.push_back(T2A(pProjectProperties->GetCompany()));
    file.header().file_name().setorganization(organizations);
    //file.header().file_name().preprocessor_version(); // this is info about the toolkit we are using which is IfcOpenShell... this field is filled in by default

    std::vector<std::string> file_description;
    std::ostringstream os;
    os << "ViewDefinition [Alignment-basedView]" << std::ends;
    file_description.push_back(os.str().c_str());
    file.header().file_description().setdescription(file_description);

    std::_tostringstream _os;
    // https://github.com/buildingSMART/IFC4.x-IF/tree/header-policy/docs/IFC-file-header#originating_system
    _os << _T("Washington State Department of Transportation") << _T(" - ") << _T("BridgeLink:") << (pDocType->IsPGSuperDocument() ? _T("PGSuper") : _T("PGSplice")) << _T(" - ") << pVersionInfo->GetVersion(true).GetBuffer() << std::ends;
    std::string strVersion(T2A(_os.str().c_str()));
    file.header().file_name().setoriginating_system(strVersion);

    //auto project = file.addProject(); // Don't like the default units in IfcOpenShell so we have do build our own
    /////////////////////////// The following is copied from hierarchy_helper<Schema>::addProject and tweaked
    std::vector<typename Schema::IfcUnit> units;

    // define the 5 fundamental units consistent with PSGuper
    // A more general implementation would create each unit based on WBFL::Units::System::GetMassUnit(), GetLengthUnit(), etc
    auto unit1 = file.create<typename Schema::IfcSIUnit>().initialize(Schema::IfcUnitEnum::IfcUnit_LENGTHUNIT, std::nullopt, Schema::IfcSIUnitName::IfcSIUnitName_METRE);
    auto unit2 = file.create<typename Schema::IfcSIUnit>().initialize(Schema::IfcUnitEnum::IfcUnit_MASSUNIT, Schema::IfcSIPrefix::IfcSIPrefix_KILO, Schema::IfcSIUnitName::IfcSIUnitName_GRAM);
    auto unit3 = file.create<typename Schema::IfcSIUnit>().initialize(Schema::IfcUnitEnum::IfcUnit_TIMEUNIT, std::nullopt, Schema::IfcSIUnitName::IfcSIUnitName_SECOND);
    auto unit4 = file.create<typename Schema::IfcSIUnit>().initialize(Schema::IfcUnitEnum::IfcUnit_PLANEANGLEUNIT, std::nullopt, Schema::IfcSIUnitName::IfcSIUnitName_RADIAN);
    auto unit5 = file.create<typename Schema::IfcSIUnit>().initialize(Schema::IfcUnitEnum::IfcUnit_THERMODYNAMICTEMPERATUREUNIT, std::nullopt, Schema::IfcSIUnitName::IfcSIUnitName_DEGREE_CELSIUS);

    units.push_back(unit1);
    units.push_back(unit2);
    units.push_back(unit3);
    units.push_back(unit4);
    units.push_back(unit5);

    auto unit_assignment = file.create<typename Schema::IfcUnitAssignment>().initialize(units);

    std::vector<typename Schema::IfcRepresentationContext> rep_contexts;
    auto project = file.create<typename Schema::IfcProject>().initialize(ifcopenshell::global_id(), owner_history, std::string("MyProject"), std::nullopt, std::nullopt, std::nullopt, std::nullopt, rep_contexts, unit_assignment);
    ///////////////////////////////////////// end of copy from hierarchy_helper<Schema>::addProject


    auto site = file.addSite(project);

    std::string bridge_name(T2A(pProjectProperties->GetBridgeName()));
    if (bridge_name.empty()) bridge_name = "Unnamed Bridge";

    std::string project_name = bridge_name + std::string(" Project");
    project.setName(project_name);

    std::string site_name = std::string("Site of ") + bridge_name;
    site.setName(site_name);

    owner_history.OwningApplication().setApplicationFullName(std::string(pDocType->IsPGSuperDocument() ? "BridgeLink:PGSuper" : "BridgeLink:PGSplice"));
    owner_history.OwningApplication().setApplicationIdentifier(std::string(pDocType->IsPGSuperDocument() ? "PGSuper" : "PGSplice"));
    owner_history.OwningApplication().setVersion(std::string(T2A(pVersionInfo->GetVersion(true))));
    // owner_history.OwningApplication().ApplicationDeveloper() is IfcOrganization
    auto organization = owner_history.OwningApplication().ApplicationDeveloper();
    organization.setIdentification(std::string("Washington State Department of Transportation, Bridge and Structures Office"));
    organization.setName(std::string("Richard Brice, PE"));

    // this is an optional parameter, but the AASHTO IDS requires it
    std::vector<typename Schema::IfcActorRole> roles;
    auto role = file.create<typename Schema::IfcActorRole>().initialize(Schema::IfcRoleEnum::IfcRole_CIVILENGINEER, std::nullopt, std::nullopt);

    roles.push_back(role);
    organization.setRoles(roles);

    owner_history.OwningApplication().setApplicationDeveloper(organization);

    // IfcPerson, also assign IfcActorRole
    auto person = file.getSingle<typename Schema::IfcPerson>();
    person.setRoles(roles);
 }

template <typename Schema>
void CreateSiteLocalPlacement(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker)
{
   GET_IFACE2(pBroker, IBridge, pBridge);

   // get the alignment intersection point of the first and last piers
   auto nPiers = pBridge->GetPierCount();

   CComPtr<IPoint2d> pntFirstLeft, pntFirstAlignment, pntFirstBridge, pntFirstRight;
   pBridge->GetPierPoints(0, pgsTypes::pcGlobal, &pntFirstLeft, &pntFirstAlignment, &pntFirstBridge, &pntFirstRight);

   CComPtr<IPoint2d> pntLastLeft, pntLastAlignment, pntLastBridge, pntLastRight;
   pBridge->GetPierPoints(nPiers - 1, pgsTypes::pcGlobal, &pntLastLeft, &pntLastAlignment, &pntLastBridge, &pntLastRight);

   Float64 x1, y1, x2, y2;
   pntFirstAlignment->Location(&x1, &y1);
   pntLastAlignment->Location(&x2, &y2);

   // bounding box of the two pier/alignment intersection points
   Float64 minX = Min(x1, x2);
   Float64 maxY = Max(y1, y2);

   // site local placement is the top left corner of the bounding box.
   // addSite() already created a default IfcLocalPlacement at the origin - update its location in
   // place instead of building a new placement chain, which would leave the original one unreferenced (IFC106)
   auto site = file.getSingle<typename Schema::IfcSite>();
   auto site_placement = site.ObjectPlacement().template as<typename Schema::IfcLocalPlacement>();
   CHECK(site_placement);
   auto placement_3d = site_placement.RelativePlacement().template as<typename Schema::IfcAxis2Placement3D>();
   CHECK(placement_3d);
   auto location = placement_3d.Location().template as<typename Schema::IfcCartesianPoint>();
   CHECK(location);
   location.setCoordinates(std::vector<double>{minX, maxY, 0.0});

   auto anchor = map_to_lonlat(pBroker, minX, maxY);
   site.setRefLongitude(GetCompoundPlaneAngleMeasure<Schema>(anchor.first));
   site.setRefLatitude(GetCompoundPlaneAngleMeasure<Schema>(anchor.second));
   site.setRefElevation(0.0);

}

template <typename Schema>
void CreateGeoreferencing(hierarchy_helper<Schema>& file, std::shared_ptr<WBFL::EAF::Broker> pBroker)
{
   USES_CONVERSION;

   GET_IFACE2(pBroker, IGeoreferencing, pGeoRef);
   const auto& georef = pGeoRef->GetGeoreferencingData();

   auto map_unit = CreateMapUnit<Schema>(file, georef);

   auto projected_crs = file.create<typename Schema::IfcProjectedCRS>().initialize(
      std::string("EPSG:").append((LPCSTR)T2A(georef.Name)),
      std::string(T2A(georef.Description)),
      std::string(T2A(georef.GeodeticDatum)),
      std::string("EPSG:").append(T2A(georef.VerticalDatum)),
      std::string(T2A(georef.MapProjection)),
      georef.MapZone.IsEmpty() ? std::nullopt : std::optional<std::string>(std::string(T2A(georef.MapZone))),
      map_unit);


   typename Schema::IfcMapConversion map_conversion;
   if (georef.IsMapConversionValid)
   {
      // echo back exactly what was imported - do not recompute
      auto geometric_representation_context = file.getRepresentationContext(std::string("Model"));
      geometric_representation_context.setContextType(std::string("Model")); // getRepresentationContext sets ContextIdentifier, not ContextType - GEM051 checks ContextType
      map_conversion = file.create<typename Schema::IfcMapConversion>().initialize(
         geometric_representation_context, projected_crs,
         georef.Eastings, georef.Northings, georef.OrthogonalHeight,
         georef.XAxisAbscissa, georef.XAxisOrdinate, georef.Scale);
   }
   else
   {
      map_conversion = create_map_conversion<Schema>(file, pBroker, projected_crs);
   }
}

template <typename Schema>
bool CIfcExporter::BuildModel(std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& export_options, const CString& strFilePath, const CExportProfile& profile)
{
   USES_CONVERSION;

   // the profile's option overrides. Throws if the options can't be used with the profile (e.g. an extension's round trip)
   CIfcExportOptions options = profile.Apply(export_options);

   // a round trip export names the elements it writes, for the merge into the copy of the source model
   IfcExportIdentities identities;
   bool bRoundTrip = !options.source_model.IsEmpty();

   // PGSplice analyzes with the time-step method, which is slow, and the IFC model is input data. Values that need
   // analysis results (cambers) are left out, so an export doesn't start the analysis
   {
      GET_IFACE2(pBroker, IDocumentType, pDocType);
      if (pDocType->IsPGSpliceDocument())
         options.include_analysis_values = false;
   }
   if (bRoundTrip && !options.export_identities)
      options.export_identities = &identities;
   m_MergeResult = RoundTripMergeResult();
   if (bRoundTrip)
   {
      std::error_code ec;
      if (std::filesystem::equivalent(std::filesystem::path(options.source_model.GetString()), std::filesystem::path(strFilePath.GetString()), ec))
         throw std::runtime_error("The export can't replace the IFC model the project was imported from. Choose another file.");
   }

   GET_IFACE2(pBroker, IEAFProgress, pProgress);
   WBFL::EAF::AutoProgress ap(pProgress);
   pProgress->UpdateMessage(_T("Exporting IFC model"));

   m_MappingTableFiles.clear();
   m_ExtensionLog.clear();

   // the file outlives the session, because an export extension's hooks can hold its elements until the session ends
   hierarchy_helper<Schema> file;

   // the mapping table for the property sets, and the profile's hooks (and an export extension's targets and roles).
   // Throws CIfcMappingTableException if the table can't be used, CIfcExtensionException if the extension can't be used
   CIfcExportSession session(options, profile);
   for (const auto& table_file : session.GetTable().GetFiles())
      m_MappingTableFiles.push_back(DescribeTableFile(table_file));

   // what the hooks logged, whether the export succeeds or not (e.g. what a hook logged before it failed)
   struct CopyLog
   {
      CIfcExportSession& session;
      std::vector<std::string>& log;
      ~CopyLog() { log = session.GetHookLog(); }
   } copy_log{ session, m_ExtensionLog };

   InitializeFile<Schema>(file, pBroker, strFilePath); // creates project and site

   // Buffers the reinforcement relationships (aggregation, typing, material,
   // classification, shared property sets) and emits each one once in Flush()
   // below. Authoring them per bar is O(n^2) on IfcOpenShell 0.9 - see
   // RebarRelationshipBatch.h.
   RebarRelationshipBatch<Schema> rebar_batch;

   auto project = file.getSingle<typename Schema::IfcProject>();
   ExportContext project_context{ pBroker, &options };
   WritePropertySets<Schema>(file, ElementKind::Project, project, project_context, PropertySetDeclaration::Condition::Always);
   Identify(options, roundtrip_key::Project(), project);
   Identify(options, roundtrip_key::Site(), file.getSingle<typename Schema::IfcSite>());

   CreateSiteLocalPlacement<Schema>(file, pBroker);
   CreateGeoreferencing<Schema>(file, pBroker);

   if constexpr (std::is_same_v<Schema, IfcExport::Schema>)
      session.StartHooks(file, pBroker, options);
   RecordExportedElement<Schema>([&](auto& elements)
      {
         elements.project = project;
         elements.site = file.template getSingle<typename Schema::IfcSite>();
      });
   CallExportHook<Schema>("OnExportBegin", &IfcExport::IHooks::OnExportBegin);


   if (options.model_elements == CIfcExportOptions::ModelElements::GirderOnly)
   {
      if (options.classify)
         WriteClassificationSystems<Schema>(file); // the source of the girder's classification

      CreateGirder<Schema>(file, pBroker, options, rebar_batch);
   }
   else
   {
      if (options.classify)
      {
         WriteClassificationSystems<Schema>(file);

         auto site = file.getSingle<typename Schema::IfcSite>();
         Classify<Schema>(file, ElementKind::Project, project, options);
         Classify<Schema>(file, ElementKind::Site, site, options);

         WritePropertySets<Schema>(file, ElementKind::Project, project, project_context, PropertySetDeclaration::Condition::Classify);
      }

      ReportProgress(pBroker, _T("Exporting the alignment"));
      CreateAlignment<Schema>(file, pBroker, options); // creates alignment and aggregates with project, references into site spatial structure

      if (options.model_elements == CIfcExportOptions::ModelElements::AlignmentAndBridge)
      {
         CreateBridge<Schema>(file, pBroker, options, rebar_batch); // creates bridge with site spatial structure
      }
   }

   // Emit the buffered reinforcement relationships - one instance per relating
   // object, each with its complete member list set in a single write.
   ReportProgress(pBroker, _T("Exporting the reinforcement relationships"));
   rebar_batch.Flush(file);

   CallExportHook<Schema>("OnModelComplete", &IfcExport::IHooks::OnModelComplete);

   // Declare project units for values that rely on them (e.g. quantities without their own unit)
   AddUsedProjectUnits(file);

   if (bRoundTrip)
   {
      pProgress->UpdateMessage(_T("Updating a copy of the IFC model"));
      GET_IFACE2(pBroker, IIfcRoundTrip, pRoundTrip);
      m_MergeResult = MergeIntoSourceModel(file, *options.export_identities, pRoundTrip->GetRoundTripRegistry(), session.GetTable(),
         std::filesystem::path(options.source_model.GetString()), std::filesystem::path(strFilePath.GetString()));

      // the girders have the source's GlobalIds in the result (the design-value IDS pins them)
      if (options.segment_global_ids)
      {
         for (auto& [segmentKey, global_id] : *options.segment_global_ids)
         {
            if (auto found = m_MergeResult.global_ids.find(global_id); found != m_MergeResult.global_ids.end())
               global_id = found->second;
         }
      }
   }
   else
   {
      pProgress->UpdateMessage(_T("Writing the IFC file"));
      std::ofstream ofs(T2A(strFilePath));
      ofs << file;
   }

   session.SetSucceeded();
   return true;
}


CIfcExporter::CIfcExporter(void)
{
}

CIfcExporter::~CIfcExporter(void)
{
}

bool CIfcExporter::BuildModel(std::shared_ptr<WBFL::EAF::Broker> pBroker, const CIfcExportOptions& options, const CString& strFilePath, const CExportProfile& profile)
{
   bool bResult = false;
   switch (options.schema)
   {
   case CIfcExportOptions::Schema::Schema_4x3_add2: bResult = BuildModel<IfcSchema>(pBroker, options, strFilePath, profile); break;
   default:
      CHECK(false); // is there a new typename Schema type
   }

   return bResult;
}
