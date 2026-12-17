/**
 * Tests for the filtered stock lists: the property a list is filtered by is
 * shown as the second column, without changing what the user has saved.
 */

import { describe, expect, it } from 'vitest'

import {
  getColumnOrderForPreset,
  getColumnVisibilityForPreset,
  getColumnVisibilityToSave,
  getDefaultSortingForPreset,
  getPresetPropertyColumnId,
} from '~/components/inventory/stock-table/inventory-stock-preset-columns'

describe('getPresetPropertyColumnId', () => {
  it('returns the column of the property each filtered list is filtered by', () => {
    expect(getPresetPropertyColumnId('expired')).toBe('expiryDate')
    expect(getPresetPropertyColumnId('low_stock')).toBe('inventoryStatus')
    expect(getPresetPropertyColumnId('favorite_low_stock')).toBe('inventoryStatus')
    expect(getPresetPropertyColumnId('archived')).toBe('archivedAt')
  })

  it('returns no column for the lists that keep the saved layout', () => {
    expect(getPresetPropertyColumnId('all')).toBeNull()
    expect(getPresetPropertyColumnId('favorite')).toBeNull()
  })
})

describe('getDefaultSortingForPreset', () => {
  it('sorts each filtered list by its property column, descending', () => {
    expect(getDefaultSortingForPreset('expired')).toEqual([{ id: 'expiryDate', desc: true }])
    expect(getDefaultSortingForPreset('low_stock')).toEqual([{ id: 'inventoryStatus', desc: true }])
    expect(getDefaultSortingForPreset('favorite_low_stock')).toEqual([{ id: 'inventoryStatus', desc: true }])
    expect(getDefaultSortingForPreset('archived')).toEqual([{ id: 'archivedAt', desc: true }])
  })

  it('leaves the other lists without a sorting, so the backend default applies', () => {
    expect(getDefaultSortingForPreset('all')).toEqual([])
    expect(getDefaultSortingForPreset('favorite')).toEqual([])
  })
})

describe('getColumnOrderForPreset', () => {
  it('leaves the saved order of the "All items" list untouched', () => {
    const savedColumnOrder = ['location', 'productName', 'expiryDate']

    expect(getColumnOrderForPreset('all', savedColumnOrder, {})).toBe(savedColumnOrder)
    expect(getColumnOrderForPreset('all', [], {})).toEqual([])
  })

  it('puts the property column after the product name when nothing is saved', () => {
    expect(getColumnOrderForPreset('expired', [], {})).toEqual(['productName', 'expiryDate'])
    expect(getColumnOrderForPreset('low_stock', [], {})).toEqual(['productName', 'inventoryStatus'])
    expect(getColumnOrderForPreset('favorite_low_stock', [], {})).toEqual(['productName', 'inventoryStatus'])
    expect(getColumnOrderForPreset('archived', [], {})).toEqual(['productName', 'archivedAt'])
  })

  it('moves the property column to second place inside a saved order', () => {
    const savedColumnOrder = ['location', 'productName', 'notes', 'expiryDate']

    expect(getColumnOrderForPreset('expired', savedColumnOrder, {})).toEqual([
      'location',
      'expiryDate',
      'productName',
      'notes',
    ])
  })

  it('moves the property column back to second place when it was saved first', () => {
    const savedColumnOrder = ['expiryDate', 'productName', 'notes']

    expect(getColumnOrderForPreset('expired', savedColumnOrder, {})).toEqual(['productName', 'expiryDate', 'notes'])
  })

  it('counts "second" among visible columns, skipping hidden columns at the start', () => {
    const savedColumnOrder = ['favorite', 'productName', 'notes', 'expiryDate']
    const savedColumnVisibility = { favorite: false }

    expect(getColumnOrderForPreset('expired', savedColumnOrder, savedColumnVisibility)).toEqual([
      'favorite',
      'productName',
      'expiryDate',
      'notes',
    ])
  })

  it('does not change the saved order array itself', () => {
    const savedColumnOrder = ['location', 'productName', 'expiryDate']

    getColumnOrderForPreset('expired', savedColumnOrder, {})

    expect(savedColumnOrder).toEqual(['location', 'productName', 'expiryDate'])
  })
})

describe('getColumnVisibilityForPreset', () => {
  it('shows the property column even when the user has hidden it', () => {
    const savedColumnVisibility = { expiryDate: false, notes: false }

    expect(getColumnVisibilityForPreset('expired', savedColumnVisibility)).toEqual({ expiryDate: true, notes: false })
    expect(savedColumnVisibility).toEqual({ expiryDate: false, notes: false })
  })

  it('leaves the saved visibility of the "All items" list untouched', () => {
    const savedColumnVisibility = { expiryDate: false }

    expect(getColumnVisibilityForPreset('all', savedColumnVisibility)).toBe(savedColumnVisibility)
  })
})

describe('getColumnVisibilityToSave', () => {
  it('keeps the hidden state the user saved for the property column', () => {
    const nextColumnVisibility = { expiryDate: true, notes: true }
    const savedColumnVisibility = { expiryDate: false, notes: false }

    expect(getColumnVisibilityToSave('expired', nextColumnVisibility, savedColumnVisibility)).toEqual({
      expiryDate: false,
      notes: true,
    })
  })

  it('does not add the property column when the user never saved a value for it', () => {
    const nextColumnVisibility = { expiryDate: true, notes: false }

    expect(getColumnVisibilityToSave('expired', nextColumnVisibility, {})).toEqual({ notes: false })
  })

  it('ignores an attempt to hide the property column in its own list', () => {
    const nextColumnVisibility = { inventoryStatus: false }

    expect(getColumnVisibilityToSave('low_stock', nextColumnVisibility, {})).toEqual({})
  })

  it('saves every change as it is in the "All items" list', () => {
    const nextColumnVisibility = { expiryDate: false }

    expect(getColumnVisibilityToSave('all', nextColumnVisibility, { expiryDate: true })).toBe(nextColumnVisibility)
  })
})
